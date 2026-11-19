#!/bin/bash

#SBATCH --time=1-0:00:00
#SBATCH --mem=100G
#SBATCH -c 12
#SBATCH --partition=scavenger
#SBATCH --mail-type=ALL
#SBATCH --output=log/.out
#SBATCH --error=log/.err

source miniconda3/etc/profile.d/conda.sh
conda activate ntsynt

OUT_DIR=ntsynt/outputs/mash
mkdir -p ${OUT_DIR}

mkdir -p ntsynt/outputs/trial1/ntsynt_tmp
export TMPDIR=ntsynt/outputs/trial1/ntsynt_tmp

cd ${OUT_DIR}

#Run ntsynt to build synteny blocks
ntSynt -d 1 ntsynt/data/hops_hap1_full.fa \
	ntsynt/data/hops_hap2_full.fa \
	ntsynt/data/inina_hap1_full.fa \
	ntsynt/data/inina_hap2_full.fa \
	ntsynt/data/Mmur3.0_chromosomes_1-32_X.fa
