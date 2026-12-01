# Plan: Gate B2 — Detect and count

**Family:** immunoglobulin constant regions (IGH, IGK, IGL)
**Input:** Stage A4 genome BAM `results/a4/run1.sorted.bam` (94.14% primary mapped, 752,692 reads)
**Reference:** *Desmodus rotundus* GCF_022682495.2 (genomic FASTA + GTF)

---

## What the stage asks for (from the handout)

- Extract reads mapping to each gene in the family, and count them.
- Decide and state how multi-mapping reads are handled ("will matter enormously for immunoglobulins").
- Normalise, justify it, and state its limits with a single sample.
- Set a detection threshold, apply it consistently, and defend it.
- Make a figure of expression across the family.

**Gate:** most abundant gene, its raw read count, and the number of genes called detected.

---

## Steps

### Step 1 — Find the Ig genes in the annotation (`codes/b2_ig.sh`, part 1)
Keyword survey of GTF gene lines for `immunoglobulin`, symbols `IG[HKL]*`, `JCHAIN`.
Result: 110 immunoglobulin-related genes (75 protein_coding, 18 V_segment, 12 pseudogene, 5 C_region).

> Comment: most of the 110 are *not* antibody genes. They are Fc receptors, Ig-like domain proteins,
> RBPJ ("recombination signal binding protein for immunoglobulin kappa J region") and similar.

### Step 2 — Second survey: genes named without the word "immunoglobulin"
```bash
awk -F'\t' '$3=="gene"' $G | grep -i -E 'description "[^"]*(Ig (gamma|alpha|mu|delta|epsilon|kappa|lambda)|chain C region|kappa (light )?chain|lambda (light )?chain|heavy chain)|gene_biotype "C_region"'
```
> Comment: the first survey **missed IgG and IgA**. NCBI named them
> "immunoglobulin gamma-1 heavy chain-like" and "Ig alpha-1 chain C region-like".
> The second search found them. It also returned T-cell receptor constants (C_region biotype,
> but TCR, not Ig) and many ferritin, myosin and dynein "heavy chain" genes (false hits).

### Step 3 — Define the family (`results/ig_family.tsv`)
| Label | Gene ID | Description |
|---|---|---|
| IGHM | LOC112322323 | immunoglobulin heavy constant mu-like |
| IGHG | LOC112322324 | immunoglobulin gamma-1 heavy chain-like |
| IGHA | LOC112322327 | Ig alpha-1 chain C region-like |
| IGHE | LOC112322321 | immunoglobulin heavy constant epsilon-like |
| IGLC6a | LOC139441055 | immunoglobulin lambda constant 6-like |
| IGLC6b | LOC128780228 | immunoglobulin lambda constant 6-like |
| IGLC1 | LOC112301931 | immunoglobulin lambda constant 1-like |

Excluded: IGHMBP2 (helicase, matched the symbol pattern `IGH[MDGEA]…` by accident), TRBC/TRGC/TRDC (T-cell receptor),
Fc receptors, RBPJ/RBPJL, all ferritin/myosin/dynein/clathrin/ITIH "heavy chain" genes.
**Not annotated:** IGKC (kappa constant) and IGHD (IgD).

### Step 4 — First count, by gene span (`codes/b2_ig.sh`, part 3): **superseded**
Counted primary, strand-matched reads overlapping each gene's start–end span.
Result: IGHM 4,905, IGLC6a 3,563, IGHE 188.

> Comment, why this was wrong: the IGHG and IGHA gene models span the whole IGH locus
> (IGHA 15,830,749–15,916,921; IGHG 15,856,856–15,916,330), from the shared V(D)J/leader exon at about 15.916 Mb
> down to their own constant exons. Both **contain IGHM** (15,904,764–15,915,806).
> An IgG or IgA read splices from the V exon across the locus, so its alignment span covers IGHM
> and it was counted as IgM. Kept in `codes/` as the documented wrong turn.

### Step 5 — Exon-based count (`codes/b2_ig_exon.py`, run by `codes/run_b2_ig.sh`)
For each family gene: merge the exons of all its transcripts, then **remove exon positions shared with
another family gene** (the V(D)J/leader exons), leaving each gene's own constant-region exons.
For each primary, strand-matched read: split the alignment into aligned blocks from the CIGAR and assign
the read to the gene whose own exons it covers most. A read counts at most once. Reads covering no
unique exon are unassigned; ties are ambiguous (there were 0).

```bash
cd /users/smaslini/vamp/binf6350_001
sbatch scripts/run_b2_ig.sh            # job 26445; log: results/b2_ig_exon_26445.log
```
Output: `results/b2_ig/run1_exon_counts.tsv` (copy from the cluster to `results/`).

### Step 6 — Figure (`codes/make_b2_figure.py`)
```bash
python scripts/make_b2_figure.py results/b2_ig/run1_exon_counts.tsv results/b2_ig/b2_ig_expression.png
```
Every gene is shown, including zero-count and not-annotated genes, with the threshold marked.

### Step 7 — Gate
| Question | Answer |
|---|---|
| Most abundant gene | **IGHG**, immunoglobulin gamma-1 heavy chain-like (LOC112322324) |
| Raw read count | **5,901** |
| Genes detected (≥10 reads) | **4** (IGHG, IGLC6a, IGHM, IGHA) |

---

## Environment
| Item | Value |
|---|---|
| Cluster | gal-i9, partition Centaurus |
| Modules | samtools/1.19, anaconda3/2023.09 (Python 3.11.7) |
| Job | 26445 (exon-based count), about 1 min |

## Checklist
- [x] Family defined from two annotation surveys; false hits removed
- [x] Span-count problem found and fixed with exon-based assignment
- [x] Counts, CPM, threshold, figure
- [ ] Copy `run1_exon_counts.tsv` from the cluster into `results/`
- [ ] Gate submitted (IGHG / 5901 / 4); result recorded here
- [ ] Redo Gate B1 for immunoglobulins (the B1 folder currently holds an MHC list)
