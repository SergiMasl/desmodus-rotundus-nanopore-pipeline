#!/bin/bash
#SBATCH --job-name=b2_ig
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=2
#SBATCH --mem=8GB
#SBATCH --partition=Centaurus
#SBATCH --output=/users/smaslini/vamp/binf6350_001/logs/b2_ig_exon_%j.out

# Stage B2, immunoglobulin constant regions: exon-based counts per gene
set -euo pipefail
P=/users/smaslini/vamp/binf6350_001
G=$P/bat_spleens/Desmodus_rotundus_references/GCF_022682495.2_HLdesRot8A.1_genomic.gtf
RUN=${1:-run1}

module load samtools/1.19
module load anaconda3/2023.09
samtools --version | head -1
python --version

python $P/scripts/b2_ig_exon.py $G $P/results/b2_ig/ig_family.tsv \
  $P/results/a4/${RUN}.sorted.bam $P/results/b2_ig/${RUN}_exon 1 5 10 20 50
