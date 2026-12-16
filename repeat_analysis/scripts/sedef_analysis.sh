#!/bin/bash
#SBATCH --job-name=sedef
#SBATCH --output=log/sedef_%j.out
#SBATCH --error=log/sedef_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

SEDEF_DIR=${1}
GENOME_FA=${2}
OUT_DIR=${3}

mkdir -p ${OUT_DIR}

source miniconda3/etc/profile.d/conda.sh
conda activate sedef_env
export PATH="${SEDEF_DIR}:${PATH}"


if [[ ! -f "${GENOME_FA}.fai" ]]; then
    echo "Indexing ${GENOME_FA} with samtools faidx..."
    samtools faidx "${GENOME_FA}"
fi

echo "Starting SEDEF using ${SLURM_CPUS_PER_TASK} threads..."
sedef.sh -o "${OUT_DIR}" -j "${SLURM_CPUS_PER_TASK}" "${GENOME_FA}"

echo "SEDEF completed. Final calls written to ${OUT_DIR}/final.bed"

