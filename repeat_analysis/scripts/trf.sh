#!/bin/bash
#SBATCH --job-name=trf_array
#SBATCH --output=log/trf_%A_%a.out
#SBATCH --error=log/trf_%A_%a.err
#SBATCH --array=1-68 #change to number of chunked files
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBACTH --mail-user=.edu

CHUNK_DIR=${1}
OUT_DIR=${2}
MANIFEST=${3}

mkdir -p ${OUT_DIR}

IN_FA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST")

if [[ -z "$IN_FA" ]]; then
    echo "Error: No FASTA found for task ID ${SLURM_ARRAY_TASK_ID}" >&2
    exit 1
fi

module load TRF/4.09.1

echo "Processing: $IN_FA"
cd "$OUT_DIR"

trf "$IN_FA" 2 5 5 80 10 50 2000 -l 10 -d -h || true
