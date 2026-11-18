#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 30

#Activate conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate mapping_calling

#Set command line variables
BAM_DIR=${1}
LABEL=${2}
DIR_PATH=${3}

#Set script variables
BAM1=${BAM_DIR}/${LABEL}_p_rep1.bam
BAM2=${BAM_DIR}/${LABEL}_hap1_rep1.bam
BAM3=${BAM_DIR}/${LABEL}_hap2_rep1.bam

LABEL1=${LABEL}_p
LABEL2=${LABEL}_hap1
LABEL3=${LABEL}_hap2
OUT_DIR=${DIR_PATH}/scaffolding/outputs/pretext

mkdir -p ${OUT_DIR}

#Run script calling bam2bed.sh REP_BAM_DIR NAME_GENOME
echo "Bam 2 bed starting primary"
date

bedtools bamtobed -i ${BAM1} > ${OUT_DIR}/${LABEL1}_rep1.bed
sort -k 4 ${OUT_DIR}/${LABEL1}_rep1.bed > ${OUT_DIR}/${LABEL1}_rep1_sorted.bed

echo "Bam 2 bed starting hap 1"
date

bedtools bamtobed -i ${BAM2} > ${OUT_DIR}/${LABEL2}_rep1.bed
sort -k 4 ${OUT_DIR}/${LABEL2}_rep1.bed > ${OUT_DIR}/${LABEL2}_rep1_sorted.bed

echo "Bam 2 bed starting hap 2"
date

bedtools bamtobed -i ${BAM3} > ${OUT_DIR}/${LABEL3}_rep1.bed
sort -k 4 ${OUT_DIR}/${LABEL3}_rep1.bed > ${OUT_DIR}/${LABEL3}_rep1_sorted.bed

echo "Finished"
date
