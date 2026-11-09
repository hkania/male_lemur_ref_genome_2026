#!/bin/bash
#SBATCH --job-name=paqman
#SBATCH --output=paqman_%j.out
#SBATCH --error=paqman_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=270G
#SBATCH --time=48:00:00
#SBATCH --mail-type=ALL

#Set variables
ASSEMBLY=${1}
READS=${2}
OUT_DIR=${3}
FULL_PATH=${4} # add to the end of command line submission, full path to miniconda holding paqman environment
mkdir -p ${OUT_DIR}

#Load conda environment
source ${FULL_PATH}/miniconda3/etc/profile.d/conda.sh
conda activate paqman
#Run paqman
paqman.sh -a ${ASSEMBLY} -l ${READS} \
	-x pacbio-hifi \
	-b primates_odb10 \
	-t 64 \
	-sm 10G \
	-o ${OUT_DIR} \
	-mm 250 \
	-mk 31 \
	--resume #permits paqman to pick up where it left off if prematurely stopped
