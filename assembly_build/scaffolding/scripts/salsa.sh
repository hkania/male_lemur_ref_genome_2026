#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 40
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --time=4-00:00:00

#Activate conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate salsa_env

#Set command line variables
SAMPLE_CTG=${1}
CONTIGS=${SAMPLE_CTG}.fa
CONTIGS_FAI=${CONTIGS}.fai
BED=${2}
GRAPH=${SAMPLE_CTG}.gfa
NAME=${3}
ASM=${4}
DIR_PATH=${5}

#Set script variables
OUT_DIR=${DIR_PATH}/scaffolding/outputs/salsa/${NAME}/${ASM}

#Run SALSA calling salsa.sh FULL_FASTA_PATH_NO_.fa FULL_SORTED_BED_FILE_PATH NAME (ie. gris) ASM (ie. hap1)
echo "Starting salsa!"
date

mkdir -p ${OUT_DIR}
cd ${OUT_DIR}

run_pipeline.py -a ${CONTIGS} -l ${CONTIGS_FAI} -b ${BED} -e GATC,GANTC -o out_salsa -m yes -i 5 -g ${GRAPH}

echo "Finished"
date
