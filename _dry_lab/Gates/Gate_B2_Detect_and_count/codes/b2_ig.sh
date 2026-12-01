#!/bin/bash
#SBATCH --job-name=b2_ig
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=8GB
#SBATCH --partition=Centaurus
#SBATCH --output=/users/smaslini/vamp/binf6350_001/logs/b2_ig_%j.out

# Track B (immunoglobulins): 1) survey Ig genes in the annotation,
# 2) keep the CONSTANT-region genes (the family), 3) count reads per gene.
#
# Counting rule (multi-mapping):
#   raw_primary : primary alignments only (-F 0x904): every read counts ONCE,
#                 at minimap2's best locus; strand-aware (direct RNA = sense).
#   unique_q1   : the same with MAPQ >= 1. MAPQ 0 = equally good at several loci
#                 (e.g. IGHG subclasses, IGLC copies), so the locus is a coin flip.
set -euo pipefail
P=/users/smaslini/vamp/binf6350_001
G=$P/bat_spleens/Desmodus_rotundus_references/GCF_022682495.2_HLdesRot8A.1_genomic.gtf
RUN=${1:-run1}
BAM=$P/results/a4/${RUN}.sorted.bam
O=$P/results/b2_ig
mkdir -p $O

module load samtools/1.19
samtools --version | head -1
echo "GTF: $G"
echo "BAM: $BAM"

echo "===== 1. ALL immunoglobulin-related genes, by segment type ====="
# id, chr, start, end, strand, biotype, description
awk -F'\t' '$3=="gene"' $G \
 | grep -i -E 'immunoglobulin|gene_id "IG[HKL]|gene_id "JCHAIN' \
 | awk -F'\t' '{a=$9;
    g=a; sub(/.*gene_id "/,"",g); sub(/".*/,"",g);
    d=a; sub(/.*description "/,"",d); sub(/".*/,"",d);
    b=a; sub(/.*gene_biotype "/,"",b); sub(/".*/,"",b);
    print g"\t"$1"\t"$4"\t"$5"\t"$7"\t"b"\t"d}' \
 | sort -t$'\t' -k7,7 > $O/ig_survey.tsv
echo "immunoglobulin-related genes: $(wc -l < $O/ig_survey.tsv)"
echo "by biotype:"
cut -f6 $O/ig_survey.tsv | sort | uniq -c | sort -rn

echo "===== 2. FAMILY = constant-region genes (IGH, IGK, IGL) ====="
# kept: description says heavy/kappa/lambda CONSTANT, or symbol IGHM/D/G/E/A, IGKC, IGLC
awk -F'\t' 'tolower($7) ~ /immunoglobulin (heavy|kappa|lambda)[ -]constant/ ||
  $1 ~ /^(IGH[MDGEA][0-9A-Z]*|IGKC|IGLC[0-9]*)$/' $O/ig_survey.tsv \
 > $O/ig_family.tsv
cut -f1,2,3,7 $O/ig_family.tsv
echo "family genes located: $(wc -l < $O/ig_family.tsv)"

echo "===== 3. COUNT reads per family gene ====="
TOT=$(samtools view -c -F 0x904 $BAM)
echo "total mapped primary reads (CPM denominator): $TOT"
OUT=$O/${RUN}_ig_counts.tsv
printf "gene\tdescription\tlocus\tstrand\tgene_len_bp\traw_primary\tunique_q1\tmulti_q0\tCPM\n" > $OUT
while IFS= read -r LINE; do
  ID=$(printf '%s' "$LINE" | cut -f1)
  CHR=$(printf '%s' "$LINE" | cut -f2)
  S=$(printf '%s' "$LINE" | cut -f3)
  E=$(printf '%s' "$LINE" | cut -f4)
  STR=$(printf '%s' "$LINE" | cut -f5)
  D=$(printf '%s' "$LINE" | cut -f7)
  if [ "$STR" = "+" ]; then SF="-F 0x914"; else SF="-F 0x904 -f 0x10"; fi
  RAW=$(samtools view -c $SF $BAM "$CHR:$S-$E")
  UNI=$(samtools view -c $SF -q 1 $BAM "$CHR:$S-$E")
  CPM=$(awk -v r=$RAW -v t=$TOT 'BEGIN{printf "%.2f", 1e6*r/t}')
  printf "%s\t%s\t%s:%s-%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$ID" "$D" "$CHR" "$S" "$E" "$STR" $((E-S+1)) "$RAW" "$UNI" $((RAW-UNI)) "$CPM" >> $OUT
done < $O/ig_family.tsv

echo "===== COUNTS (sorted by raw_primary) ====="
(head -1 $OUT; tail -n +2 $OUT | sort -t$'\t' -k6,6nr)

echo "===== DETECTED at thresholds (raw_primary >= N) ====="
NG=$(($(wc -l < $OUT)-1))
for N in 1 5 10 20 50; do
  echo "  >= $N reads: $(awk -F'\t' -v n=$N 'NR>1 && $6>=n' $OUT | wc -l) of $NG genes"
done
echo "===== TOP GENE ====="
tail -n +2 $OUT | sort -t$'\t' -k6,6nr | head -1 \
 | awk -F'\t' '{print "  "$1" ("$2")  raw "$6"  unique "$7}'
echo "Wrote $O/ig_survey.tsv, $O/ig_family.tsv, $OUT"
