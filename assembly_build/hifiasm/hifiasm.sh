#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 35
#SBATCH --time=4-00:00:00

#Set variables from command line
OUTPUT_PREFIX=${4}
H1=${2}
H2=${3}
INPUT_GZ=${1}

#Activate conda env
source miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#Call hifiasm command
#Call with INPUT_FASTA_PATH H1_PATH H2_PATH OUTPUT_FILE_PATH_PREFIX
hifiasm -o ${OUTPUT_PREFIX}.asm -t32 --h1 ${H1} --h2 ${H2} \
	${INPUT_GZ}
