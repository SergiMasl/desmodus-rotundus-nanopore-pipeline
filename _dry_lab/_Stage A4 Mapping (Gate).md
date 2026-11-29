#Lab Notebook Entry — 2026-11-28 — Stage A4: Mapping

## 4.1 Goal

## Report:

Overall mapping rate as a percentage
2. The reference used
3. Exact minimap2 commands


## 4.2 Mapping to a Reference Genome

For this stage, we chose to use the genome of the common vampire bat (Desmodus rotundus) as a reference, due to the species being the closest known relative to 
the elusive white-winged vampire bat (Diaemus youngi). It is also the reference organism used in Stage B1 for defining the immunoglobulin gene family. 


## 4.3 Initial Alignment and Related Definitions: 

-ax splice: Aligns spliced RNA or cDNA sequences to a reference genome in SAM format. Crucial for this stage. 
-uf: Uses forward transcript strand information for splice-site identification, exploiting the strand-specific nature of the particular RNA sequencing. 
-k14: Uses short 14-base minimizers to improve sensitivity to noisy RNA read data. Ultimately more forgiving of sequencing errors. 

### Getting started: Use minimap2 for alignment, then convert, sort, and index with samtools. 

cd ~/batspleen/gate4_run # Or your working directory
cat > map_genome.sh << 'EOF'
#!/usr/bin/env bash
set -eo pipefail

module load seqkit minimap2 samtools 2>/dev/null || true

REF=~ /batspleen/d_rotundus_ref/GCF_022682495.2_HLdesRot8A.1_genomic.fna 
B=~ /batspleen/gate2_run/fastq_by_bin
OUT=~ /batspleen/gate4_run

#REMOVE SPACE FROM THE TILDE FOR A WORKING SCRIPT. MARKDOWN KEEPS CROSSING THESE SECTIONS OUT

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


##4.4 Tabled Information:

### Runs 1 and 2:

| Statistics           | Run 1                 | Run 2                | 
| -------------------- | --------------------- |--------------------- |
| Total Reads          | 1,149,148             | 72,701               |
| Total Mapped         | 1,102,305 (95.92%)    | 69,836 (96.06%)      |
| Primary Reads        | 799,535               | 50,482               |
| Primary Mapped Reads | 752,692               | 47,617               | 
| Primary Map Rate(%)  | 94.14                 | 94.32                | 
| Unmapped Reads       | 46,843 (5.86%)        | 2,865 (5.68%)        | 
| Secondary Alignments | 346,833               | 21,989               |
| Supplem. Alignments  | 2,780                 | 230                  |
| Total Alignment Recs.| 1,149,148             | 72,701               |

### Find gene info from the .gtf file:

cd ~/batspleen/d_rotundus_ref

GTF=GCF_022682495.2_HLdesRot8A.1_genomic.gtf

#1. What features does this .gtf contain

grep -v '^#' $GTF | cut -f3 | sort | uniq -c | sort -nr

#2. Immunoglobulin gene info: chromosome, start, end, strand, ID, biotype, description

awk -F'\t' '$3=="gene" && tolower($9) ~ /immunoglobulin/' $GTF | awk -F'\t' '{

  match($9,/gene_id "[^"]*"/);      id=substr($9,RSTART+9,RLENGTH-10);
  
  match($9,/description "[^"]*"/);  d=substr($9,RSTART+13,RLENGTH-14);
  
  match($9,/gene_biotype "[^"]*"/); b=substr($9,RSTART+14,RLENGTH-15);
  
  print $1"\t"$4"\t"$5"\t"$7"\t"id"\t"b"\t"d}' | sort -k1,1 -k2,2n > ~/batspleen/gate4_run/ig_genes.tsv

wc -l ~/batspleen/gate4_run/ig_genes.tsv

cut -f1 ~/batspleen/gate4_run/ig_genes.tsv | sort | uniq -c     #how many in a chromosome

head -n 30 ~/batspleen/gate4_run/ig_genes.tsv


*Let's look at: NC_071397.1: 1500000-1950000 (Contains MHC genes, part of Immunoglobulin Superfamily)*
Will later omit the MHC genes from downstream analyses, since they are not in the same family. 


## 4.5 Prepare files for visualization:

cd ~/batspleen/gate4_run #move to working directory

module load samtools

REF=~/batspleen/d_rotundus_ref/GCF_022682495.2_HLdesRot8A.1_genomic.fna

GTF=~/batspleen/d_rotundus_ref/GCF_022682495.2_HLdesRot8A.1_genomic.gtf

samtools faidx $REF NC_071397.1 > igv_chr.fa            #get one chromosome only

samtools faidx igv_chr.fa                                #index it

samtools view -b run1.sorted.bam NC_071397.1:1500000-1950000 -o igv_run1.bam

samtools index igv_run1.bam

awk -F'\t' '$1=="NC_071397.1"' $GTF > igv_chr.gtf

ls -lh igv_*

### Use sftp (filename) (local machine folder) to for the .gtf, .bam, and .fa files.


## 4.6 Observations: 

- No issues were found in this stage, which is a respite from Stage 3
- It appears that TAP2 gene, alongside crucial IGG superfamily genes, are located on chromosome 11 of Desmodus rotundus
- After observing with Interactive Genome Viewer, results were double-checked on NCBI's genome visualizer
- SOD2 also appears to be quite close to the TAP1 and TAP2 genes. Mutations in SOD2 can result in a decreased ability to reduce superoxide damage
- Diaemus genes have a total mapping of 96% to its close Desmodus cousin


## 4.7 Interpretation: What do these mean?

- With superficial examination in the genome viewer, Desmodus chromosome 11 appears to have a lot of "protective measure" genes
- Diaemus youngi is closely related to Desmodus rotundus, but with some clear deviation, as there must be some recent divergence. 
- Otherwise, there would be a near-100 percentage of reads mapped back to the Desmodus reference. 
- With further research, Diaemus and Desmodus diverged around 12-13 MYA. (https://www.mdpi.com/2571-550x/9/1/2)


## 4.8 What Broke?

- Nothing broke this time! Huzzah!!! (ES)
- My antivirus system and firewall were just very hesitant to let me use the Interactive Genome Viewer Desktop App (ES)


## 4.9 Next Steps:

Try to fix Stage B1, remove superfamily MHC (presented by a different group) from the immunoglobulin constant region family? Worth mentioning in the presentation
Work on Stage 5 and answer the question: Are we recovering full-length transcripts? 
Extra Credit only if time allows. 
Make a comprehensive list of citations.
