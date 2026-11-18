#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=3G
#SBATCH -p scavenger
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

#Activate conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate mapping_calling

#Set Variables
UZREF=${1}
DIR_PATH=${2}
OUT_DIR=${DIR_PATH}/scaffolding/outputs/

#Index with samtools calling samtools_index.sh UNZIPPED_FASTA
samtools faidx ${UZREF}
