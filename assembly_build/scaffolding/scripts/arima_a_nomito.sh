#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 35
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --time=4-00:00:00

#Set variables from command line
SRA=${1}
REF=${2}
HiC_R1=${3}
HiC_R2=${4}
DIR_PATH=${5}

#Set script variables
RAW_DIR=${DIR_PATH}/scaffolding/outputs/nomito/raw_bams
FILTER=${DIR_PATH}/scaffolding/scripts/filter_five_end.pl
FILT_DIR=${DIR_PATH}/scaffolding/outputs/nomito/filtered_bams

#Activate conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#Make directories if necessary
mkdir -p ${RAW_DIR}
mkdir -p ${FILT_DIR}

#Run the first step, call using arima_a.sh NAME_OF_SAMPLE SAMPLE_FASTA HIC_TRIM_1 HIC_TRIM_2
echo "Running step 1"
date

bwa mem -t 32 ${REF} ${HiC_R1} | samtools view -@ 32 -Sb - > ${RAW_DIR}/${SRA}_1.bam

bwa mem -t 32 ${REF} ${HiC_R2} | samtools view -@ 32 -Sb - > ${RAW_DIR}/${SRA}_2.bam

#Run the second step
echo "Running step 2"
date

samtools view -h ${RAW_DIR}/${SRA}_1.bam | perl ${FILTER} | samtools view -Sb - > ${FILT_DIR}/${SRA}_1.bam

samtools view -h ${RAW_DIR}/${SRA}_2.bam | perl ${FILTER} | samtools view -Sb - > ${FILT_DIR}/${SRA}_2.bam

echo "Done with arima steps 1 & 2"
date
