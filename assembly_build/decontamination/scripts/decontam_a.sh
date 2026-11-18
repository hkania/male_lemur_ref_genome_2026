#!/bin/bash

#SBATCH --mem=10G
#SBATCH -p common
#SBATCH --time=2-00:00:00

#Activate environment
source miniconda3/etc/profile.d/conda.sh
conda activate ncbi_blast

#Set command line variables
IN_GEN=${1}
OUT_GEN=${2}
HARD_GEN=${3}
OUT_DIR=${4}

mkdir -p ${OUT_DIR}

echo "Running dustmasker"
date
dustmasker -in ${IN_GEN} -level 40 -outfmt 'fasta' -out ${OUT_DIR}/${OUT_GEN}

sed '/^>/!y/atcgn/NNNNN/' ${OUT_DIR}/${OUT_GEN} > ${OUT_DIR}/${HARD_GEN}

echo "Finished!"
date
