#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=10G
#SBATCH -p scavenger

#Activate conda env
source miniconda3/etc/profile.d/conda.sh
conda activate pacbio

#Call script using sbatch bam2fasta.sh BAM_FILE_PATH OUTPUT_FILE_PATH_PREFIX
BAM=${1}
OUTPUT=${2}

bam2fasta -o ${OUTPUT} ${BAM}
