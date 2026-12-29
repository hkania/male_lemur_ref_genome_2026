#!/bin/bash
#SBATCH --job-name=hmm_flagger
#SBATCH --output=hmm_flagger_%j.out
#SBATCH --error=hmm_flagger_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

set -euo pipefail

DIPLOID_FA=${1}
HIFI_BAM=${2}
OUT_DIR=${PWD}/flagger_run_${SLURM_JOB_ID}
SCRATCH_DIR=${PWD}/flagger_run_${SLURM_JOB_ID}_SCRATCH

mkdir -p ${OUT_DIR} ${SCRATCH_DIR}
cd "${OUT_DIR}"

TOTAL_THREADS=${SLURM_CPUS_PER_TASK:-32}
FASTQ_THREADS=6
SORT_THREADS=8
MAP_THREADS=$((TOTAL_THREADS - FASTQ_THREADS - SORT_THREADS))
if [ "${MAP_THREADS}" -lt 1 ]; then MAP_THREADS=1; fi

echo "[$(date)] Starting Flagger pipeline in ${OUT_DIR}"
echo "[$(date)] Threads: minimap2=${MAP_THREADS}, samtools_fastq=${FASTQ_THREADS}, samtools_sort=${SORT_THREADS}"

#FOR THESE PATHS, YOU NEED TO HAVE THE FLAGGER CORRESPONDING TO YOUR OPERATING SYSTEM (INSTRUCTIONS ON FLAGGER GITHUB PAGE)
#AND AN ENVIRONMENT WITH SAMTOOLS, EDIT ACCORDINGLY
export PATH=/hmm-flagger-v1.2.1-linux-amd64:/miniconda3/envs/eukaryotic_genome_assembly/bin:${PATH}

if [ ! -f "${DIPLOID_FA}.fai" ]; then
    echo "[$(date)] Indexing diploid FASTA..."
    samtools faidx "${DIPLOID_FA}"
fi

echo "[$(date)] Aligning HiFi reads to diploid assembly..."
samtools fastq -@ "${FASTQ_THREADS}" "${HIFI_BAM}" \
  | minimap2 -ax map-hifi --eqx --cs -Y -L -I8g -t "${MAP_THREADS}" "${DIPLOID_FA}" - \
  | samtools sort -@ "${SORT_THREADS}" -m 2G -T "${SCRATCH_DIR}/sort_tmp" -o aligned_diploid.bam

echo "[$(date)] Indexing aligned BAM..."
samtools index -@ "${TOTAL_THREADS}" aligned_diploid.bam

echo "[$(date)] Creating whole_genome.bed and annotations_path.json..."
awk '{print $1"\t0\t"$2}' "${DIPLOID_FA}.fai" > whole_genome.bed

cat <<EOF > annotations_path.json
{
  "whole_genome": "${OUT_DIR}/whole_genome.bed"
}
EOF

echo "[$(date)] Running bam2cov..."
bam2cov \
  --bam aligned_diploid.bam \
  --output coverage_file.cov.gz \
  --annotationJson annotations_path.json \
  --baselineAnnotation whole_genome \
  --threads "${TOTAL_THREADS}"

echo "[$(date)] Running hmm_flagger..."
mkdir -p hmm_flagger_outputs

hmm_flagger \
  --input coverage_file.cov.gz \
  --outputDir hmm_flagger_outputs \
  --preset hifi \
  --labelNames Err,Dup,Hap,Col \
  --threads "${TOTAL_THREADS}"

echo "[$(date)] Pipeline complete! Base-level genome summary:"
grep "base_level" hmm_flagger_outputs/prediction_summary_final.tsv | grep "whole_genome" | grep "percentage" || true

rm -rf "${SCRATCH_DIR}"
echo "[$(date)] Done."
