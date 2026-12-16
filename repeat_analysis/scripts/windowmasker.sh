#!/bin/bash
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --time=1-00:00:00
#SBATCH --error=log/.err
#SBATCH --output=log/.out
#SBATCH --job-name=windowmasker
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G

GENOME=${1}
PREFIX=${2}

source miniconda3/etc/profile.d/conda.sh
conda activate ncbi_blast

echo "[$(date)] Starting Stage 1: Generating unit counts..."
windowmasker \
  -in "${GENOME}" \
  -infmt fasta \
  -mk_counts \
  -mem 24000 \
  -checkdup true \
  -out "${PREFIX}.counts"

echo "[$(date)] Starting Stage 2: Masking intervals..."
windowmasker \
  -in "${GENOME}" \
  -infmt fasta \
  -ustat "${PREFIX}.counts" \
  -dust true \
  -out "${PREFIX}.masked.intervals"

echo "[$(date)] WindowMasker finished successfully."

echo "[$(date)] Convert intervals to bed file"

#awk 'BEGIN{OFS="\t"} /^>/{sub(/^>/,""); sub(/ .*/,""); chr=$0; next} {print chr, $1, $2+1}' \
#  "${PREFIX}.masked.intervals" > "${PREFIX}.masked.bed"

awk '
  BEGIN { OFS="\t" }
  /^>/ { sub(/^>/,""); sub(/ .*/,""); chr=$0; next }
  /^[0-9]/ { gsub(/ - /, "\t"); print chr, $1, $2+1 }
' "${PREFIX}.masked.intervals" > "${PREFIX}.masked.bed"
