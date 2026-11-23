#!/bin/bash
#SBATCH -J Liftoff
#SBATCH --output=log/liftoff_%j.out
#SBATCH --error=log/liftoff_%j.err
#SBATCH -p scavenger
#SBATCH -c 8
#SBATCH --mem=40G
#SBATCH --time=4-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

set -euo pipefail

source miniconda3/etc/profile.d/conda.sh
conda activate Liftoff

REF_OG=${1}
REF_NEW=${2}
GFF=${3}
OUT_DIR=${4}
GEN=${5}
CHROMS=${6}

liftoff \
    -g ${GFF} -o ${GEN}.gff3 \
    -u unmapped_features_${GEN}.txt \
    -dir ${OUT_DIR} \
    -p 8 \
    -chroms ${CHROMS} \
    ${REF_NEW} ${REF_OG}
