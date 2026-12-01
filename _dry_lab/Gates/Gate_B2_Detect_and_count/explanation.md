# Explanation: Gate B2 — Detect and count (immunoglobulins)

> Working notes for the repository. The combined final report must be in our own words
> (course policy). Use this as a source of facts and reasoning, not as report text.

## 1. Where this stage sits in the project

Track A built the alignment: QC (A1) → read selection (A2) → the hemoglobin anomaly (A3) →
spliced mapping to *Desmodus rotundus* GCF_022682495.2 (A4, 94.14% of passed reads mapped).
Track B asks a biological question of that alignment for one gene family:
**B1** define the family and locate it → **B2** count and detect it → **B3** look at transcript form.

B2 converts the BAM into numbers per gene. B3 will look only at the genes B2 calls detected,
so the counting rule and threshold chosen here carry into every later result.

## 2. Why immunoglobulins in spleen

White pulp is packed with B cells, and the red pulp and marginal zone hold antibody-secreting plasma cells.
Plasma cells devote a large share of their mRNA to immunoglobulin heavy and light chains, so Ig
constant-region transcripts should rank among the most abundant in the sample.

We count the **constant regions** because every mature antibody mRNA is V(D)J joined to one constant gene.
V genes number in the hundreds and are highly variable, while constant genes are few and they define the
isotype (IgM, IgG, IgA, IgE) and light-chain type (kappa, lambda).

## 3. Multi-mapping and overlapping genes (the central decision)

Two separate problems:

**a) Overlapping gene models.** In this annotation the IGHG and IGHA models start at the shared V(D)J/leader
exon (about 15.916 Mb) and run down the locus to their own constant exons, so their spans contain IGHM.
Counting reads that overlap a gene's span assigned IgG and IgA molecules to IgM:

| Gene | Span-based count | Exon-based count |
|---|---|---|
| IGHM | 4,905 | **785** |
| IGHG | (not counted) | **5,901** |
| IGHA | (not counted) | **253** |
| IGLC6a | 3,563 | **1,253** |

Fix: each read is assigned to the gene whose **own** (non-shared) constant exons it covers most, once.

**b) Reads that fit several loci equally (MAPQ 0).** We use **primary alignments only**, so each read counts once,
at minimap2's best locus. MAPQ 0 means the read fit another locus equally well. Only 29 assigned reads had MAPQ 0
(all on IGLC6a), so paralog ambiguity barely affects these counts. That contrasts with what MHC class I or
hemoglobin would show.

**What is not counted:** reads covering only the shared V(D)J/leader exons (no constant-region evidence),
supplementary and secondary alignments, and wrong-strand reads (direct RNA reads are always sense).

## 4. Normalisation

**CPM**: counts per million mapped primary reads (denominator 752,692).

- Each direct-RNA read is one whole molecule, so a long transcript does not yield more reads per molecule
  the way short-read fragments do. A length correction (RPKM/TPM) would *penalise* long transcripts here,
  so we do not apply one.
- **Limits:** one sample, so no replicate variance and no statistical test between genes or conditions.
  CPM depends on total library composition (the hemoglobin spike from A3 takes about 19% of reads and lowers
  every other gene's CPM). Gene-to-gene comparison inside one sample is also affected by capture bias:
  poly(A) selection and the 3' start of direct RNA sequencing.

## 5. Detection threshold

**≥10 raw reads.**

| Gene | Reads |
|---|---|
| IGHG | 5,901 |
| IGLC6a | 1,253 |
| IGHM | 785 |
| IGHA | 253 |
| *gap* | |
| IGHE | 3 |
| IGLC6b | 3 |
| IGLC1 | 0 |

The counts fall into two groups with nothing between 3 and 253, so any threshold from 4 to 253 gives the
same answer (4 detected). Three reads are within what stray mis-assignment or mis-mapping from a related gene
could produce, so they are not evidence of expression. Ten is a conventional, modest floor that sits
inside the gap.

## 6. Results

- **Most abundant: IGHG (gamma-1 heavy chain-like), 5,901 reads (7,840 CPM).**
- Detected: IGHG, IGLC6a, IGHM, IGHA (**4 of 7** annotated genes).
- Heavy chains: IgG ≫ IgM > IgA, with IgE essentially absent. This fits a spleen dominated by
  class-switched IgG plasma cells.
- Light chains: all signal is **lambda** (IGLC6a). **Kappa constant is not annotated** in this reference,
  so kappa transcripts have nowhere to map. They may be among the 5.86% unmapped reads from A4, or kappa may be
  reduced in this lineage. Either way, "lambda-only" here is partly an annotation artefact and must be stated as such.
- IgD (IGHD) is not annotated either.

## 7. Caveats carried forward

- Sample *Diaemus youngi* vs reference *Desmodus rotundus*: constant regions are conserved, but sequence
  divergence can still lower MAPQ or push reads to unmapped.
- The lambda 6a count fell from 3,563 (span) to 1,253 (exon), so many reads in its span do not touch its
  annotated exons. Check in B3 (coverage plot) whether the annotation's exons are incomplete.
- Run 2 can be counted the same way (`sbatch scripts/run_b2_ig.sh run2`) as a consistency check.

## 8. Files

| File | Content |
|---|---|
| `codes/b2_ig.sh` | Survey + first (span-based, superseded) count |
| `codes/b2_ig_exon.py` | Exon-based counter (final method) |
| `codes/run_b2_ig.sh` | Slurm wrapper for the counter |
| `codes/make_b2_figure.py` | Figure from the counts table |
| `results/ig_family.tsv` | The 7-gene family |
| `results/b2_ig_exon_26445.log` | Job log with all counts |
| `results/b2_ig_expression.png` | Expression figure |
| `results/run1_exon_counts.tsv` | Counts table (copy from cluster) |
