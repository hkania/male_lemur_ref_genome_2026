#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=20G
#SBATCH -p scavenger
#SBATCH -c 20
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

#Set sbatch variables
SAMPLE=${1}

#Trim, call with FULL_PATH_TO_SAMPLE_PREFIX
zcat ${SAMPLE}_HiC_R1.fastq.gz | awk '{ if(NR%2==0) {print substr($1,6)} else {print}}' | gzip > ${SAMPLE}_HiC_R1.trim.fastq.gz
zcat ${SAMPLE}_HiC_R2.fastq.gz | awk '{ if(NR%2==0) {print substr($1,6)} else {print}}' | gzip > ${SAMPLE}_HiC_R2.trim.fastq.gz
