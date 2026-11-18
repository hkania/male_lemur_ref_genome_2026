#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=10G
#SBATCH -p common
#SBATCH -c 20
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

#set variables
ASSEMBLY=${1}
PRETEXT=${2}
OUTPUT=${3}

#activate environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate after_curation
export PYTHONPATH=/hpc/group/yoderlab/jcs165/CAROSEG/ASSEMBLY/agp-tpf-utils/src

echo "STARTING SCRIPT"
date

#run python script to generate new AGP, run with FULL_PATH_SALSA_ASM FULL_PATH_PRETEXT_MC_AGP FULL_PATH_NEW_FASTA
python /hpc/group/yoderlab/jcs165/CAROSEG/ASSEMBLY/agp-tpf-utils/src/tola/assembly/scripts/pretext_to_asm.py \
	-a ${ASSEMBLY} -p ${PRETEXT} -o ${OUTPUT}

echo "DONE WITH SCRIPT"
date
