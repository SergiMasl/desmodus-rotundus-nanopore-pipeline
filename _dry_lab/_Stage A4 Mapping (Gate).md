#Lab Notebook Entry — 2026-11-28 — Stage A4: Mapping


##Mapping to a Reference Genome

For this stage, we chose to use the genome of the common vampire bat (Desmodus rotundus) as a reference, due to the species being the closest known relative to 
the elusive white-winged vampire bat (Diaemus youngi). It is also the reference organism used in Stage B1 for defining the immunoglobulin gene family. 

##Scripts and Related Definitions: 

-ax splice: Aligns spliced RNA or cDNA sequences to a reference genome in SAM format. Crucial for this stage. 
-uf: Uses forward transcript strand information for splice-site identification, exploiting the strand-specific nature of the particular RNA sequencing. 
-k14: Uses short 14-base minimizers to improve sensitivity to noisy RNA read data. Ultimately more forgiving of sequencing errors. 


### Getting started: Using minimap2 for alignment, then convert, sort, and index with samtools. 

cd ~/batspleen/gate4_run
cat > map_genome.sh << 'EOF'
#!/usr/bin/env bash
set -eo pipefail
module load seqkit minimap2 samtools 2>/dev/null || true
REF=~/batspleen/d_rotundus_ref/GCF_022682495.2_HLdesRot8A.1_genomic.fna
B=~/batspleen/gate2_run/fastq_by_bin
OUT=~/batspleen/gate4_run
for run in 1 2; do
  cat "$B"/run${run}_*.fastq | seqkit seq --rna2dna \
    | minimap2 -ax splice -uf -k14 -t 4 "$REF" - 2> "$OUT/run${run}_minimap2.log" \
    | samtools sort -@ 4 -m 1G -o "$OUT/run${run}.sorted.bam"
  samtools index "$OUT/run${run}.sorted.bam"
  samtools flagstat "$OUT/run${run}.sorted.bam" > "$OUT/run${run}.flagstat.txt"
done
EOF
sbatch --cpus-per-task=4 --mem=16GB --time=04:00:00 --partition=Centaurus map_genome.sh


### Alignment Statistics:

Commands:

*Go to the working directory with the flagstat information:*

cat run1.flagstat.txt
cat run2.flagstat.txt


### Results Run 1:

1149148 + 0 in total (QC-passed reads + QC-failed reads)
799535 + 0 primary
346833 + 0 secondary
2780 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
1102305 + 0 mapped (95.92% : N/A)
752692 + 0 primary mapped (94.14% : N/A)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)


### Results Run 2:

72701 + 0 in total (QC-passed reads + QC-failed reads)
50482 + 0 primary
21989 + 0 secondary
230 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
69836 + 0 mapped (96.06% : N/A)
47617 + 0 primary mapped (94.32% : N/A)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)



##Tabled Information:

### Run 1:


| Statistics           | Run 1                 | Run 2                | 
| -------------------- | --------------------- |--------------------- |
| Total Reads          | 799,535               | 50,482               |
| Mapped Reads         | 752,692               | 47,617               | 
| Mapping Rate(%)      | 94.14                 | 94.32                | 
| Unmapped Reads       | XM_028515665.2        | 93.65                | 
| Secondary Alignments | XM_037040040.1        | 93.74                |
| Supplem. Alignments  | XM_037040040.1        | 93.74                |
| Total Alignment Recs.| XM_037040040.1        | 93.74                |




