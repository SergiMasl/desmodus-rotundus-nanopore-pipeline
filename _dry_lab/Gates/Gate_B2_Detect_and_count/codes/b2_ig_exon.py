#!/usr/bin/env python3
"""
BINF 6350 Track B, Stage B2 (immunoglobulin constant regions): exon-based counting.

Why exon-based: the IGHG and IGHA gene models span the whole IGH locus (from the
shared V(D)J exon down to their own constant exons), so they CONTAIN the IGHM gene.
Counting reads that merely overlap a gene's span therefore counts IgG/IgA reads as
IgM. Here each read is assigned by the bases it aligns to each gene's OWN exons:

  * exons of all transcripts of each family gene are merged per gene;
  * exon positions shared by two or more family genes (the V(D)J / leader exons)
    are removed, leaving each gene's unique (constant-region) exonic positions;
  * every PRIMARY alignment (-F 0x904) on the gene's strand is split into aligned
    blocks from its CIGAR; the read goes to the gene whose unique exons it covers
    most. Covering none -> 'unassigned' (e.g. a read of the V region only).
    A tie between genes -> 'ambiguous'. A read counts at most once.
  * mapq0 = assigned reads with MAPQ 0 (equally good elsewhere in the genome).

Usage: python b2_ig_exon.py <genomic.gtf> <family.tsv> <sorted.bam> <out_prefix> [min_reads...]
  family.tsv: tab-separated, header, columns gene_id <TAB> label
"""
import re
import subprocess
import sys
from collections import defaultdict

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def overlap_len(blocks, exons):
    n = 0
    for bs, be in blocks:
        for es, ee in exons:
            if ee < bs:
                continue
            if es > be:
                break
            n += min(be, ee) - max(bs, es) + 1
    return n


def subtract(iv, cuts):
    out = []
    for s, e in iv:
        segs = [(s, e)]
        for cs, ce in cuts:
            nxt = []
            for a, b in segs:
                if ce < a or cs > b:
                    nxt.append((a, b))
                    continue
                if a < cs:
                    nxt.append((a, cs - 1))
                if ce < b:
                    nxt.append((ce + 1, b))
            segs = nxt
        out.extend(segs)
    return out


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    gtf, fam, bam, out = sys.argv[1:5]
    import os
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    thresholds = [int(x) for x in sys.argv[5:]] or [1, 5, 10, 20, 50]

    labels = {}
    with open(fam) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if f and f[0]:
                labels[f[0]] = f[1] if len(f) > 1 else ""

    info, exons = {}, defaultdict(list)
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            m = re.search(r'gene_id "([^"]+)"', f[8])
            if not m or m.group(1) not in labels:
                continue
            gid = m.group(1)
            if f[2] == "gene":
                d = re.search(r'description "([^"]*)"', f[8])
                info[gid] = (f[0], int(f[3]), int(f[4]), f[6], d.group(1) if d else "")
            else:
                exons[gid].append((int(f[3]), int(f[4])))

    missing = [g for g in labels if g not in info]
    for g in missing:
        print(f"WARNING: {g} not in GTF", file=sys.stderr)
    genes = [g for g in labels if g in info]
    merged = {g: merge(exons[g] or [(info[g][1], info[g][2])]) for g in genes}

    # remove exonic positions shared with another family gene on the same chr+strand
    uniq = {}
    for g in genes:
        c, _, _, st, _ = info[g]
        others = [iv for h in genes if h != g and info[h][0] == c and info[h][3] == st
                  for iv in merged[h]]
        uniq[g] = merge(subtract(merged[g], merge(others))) if others else merged[g]

    tot = int(subprocess.run(["samtools", "view", "-c", "-F", "0x904", bam],
                             capture_output=True, text=True, check=True).stdout)

    counts = {g: 0 for g in genes}
    mq0 = {g: 0 for g in genes}
    stats = defaultdict(int)
    by_chr = defaultdict(list)
    for g in genes:
        by_chr[info[g][0]].append(g)

    for c, gs in by_chr.items():
        lo = min(info[g][1] for g in gs)
        hi = max(info[g][2] for g in gs)
        p = subprocess.Popen(["samtools", "view", "-F", "0x904", bam, f"{c}:{lo}-{hi}"],
                             stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            f = line.split("\t", 6)
            flag, pos, mapq, cig = int(f[1]), int(f[3]), int(f[4]), f[5]
            strand = "-" if flag & 16 else "+"
            blocks, r = [], pos
            for n, op in CIGAR.findall(cig):
                n = int(n)
                if op in "M=XD":
                    blocks.append((r, r + n - 1))
                    r += n
                elif op == "N":
                    r += n
            best, score, tie = None, 0, False
            for g in gs:
                if info[g][3] != strand:
                    continue
                s = overlap_len(blocks, uniq[g])
                if s > score:
                    best, score, tie = g, s, False
                elif s == score and s > 0:
                    tie = True
            if best is None:
                stats["unassigned"] += 1
            elif tie:
                stats["ambiguous"] += 1
            else:
                counts[best] += 1
                if mapq == 0:
                    mq0[best] += 1
        p.wait()

    rows = []
    for g in genes:
        c, s, e, st, d = info[g]
        tx_len = sum(b - a + 1 for a, b in merged[g])
        u_len = sum(b - a + 1 for a, b in uniq[g])
        rows.append((g, labels[g], d, f"{c}:{s}-{e}", st, tx_len, u_len, counts[g], mq0[g],
                     1e6 * counts[g] / tot))
    rows.sort(key=lambda r: -r[7])
    with open(f"{out}_counts.tsv", "w") as fh:
        fh.write("gene_id\tlabel\tdescription\tlocus\tstrand\texon_len_bp\t"
                 "unique_exon_bp\traw_reads\tmapq0_reads\tCPM\n")
        for r in rows:
            fh.write("\t".join(str(x) if not isinstance(x, float) else f"{x:.2f}" for x in r) + "\n")

    print(f"total mapped primary reads (CPM denominator): {tot}")
    print(f"reads in the family's span: assigned {sum(counts.values())}, "
          f"unassigned {stats['unassigned']}, ambiguous {stats['ambiguous']}")
    print("\ngene_id         label  raw_reads  mapq0  CPM       unique_exon_bp  description")
    for r in rows:
        print(f"{r[0]:<15} {r[1]:<6} {r[7]:>9} {r[8]:>6} {r[9]:>9.2f} {r[6]:>10}      {r[2]}")
    print("\nDETECTED (raw_reads >= N):")
    for n in thresholds:
        print(f"  >= {n:<3} {sum(1 for r in rows if r[7] >= n)} of {len(rows)} located genes")
    top = rows[0]
    print(f"\nTOP GENE: {top[0]} ({top[1]}, {top[2]})  raw {top[7]}")
    print(f"Wrote {out}_counts.tsv")


if __name__ == "__main__":
    main()
