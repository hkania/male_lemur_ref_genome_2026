#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=200G
#SBATCH -p scavenger
#SBATCH -c 35

#Create HiC heatmap from assembly using pretextmap
#Activate pretext conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate pretext

#Load samtools module from cluster
module load samtools/1.14-rhel8

BAM=${1}
LABEL=${2}
DIR_PATH=${3}
OUT_DIR=${DIR_PATH}/scaffolding/outputs/pretext

#Run the samtools command to prep for pretext view, call using pretext.sh FULL_PATH_TO_UNSORTED_BAM LABEL
mkdir -p ${OUT_DIR}

echo "starting samtools & pretext mapping"
date

samtools view -h ${BAM} | PretextMap -o ${OUT_DIR}/${LABEL}_map.pretext --sortby length --mapq 10

echo "Finished"
date

