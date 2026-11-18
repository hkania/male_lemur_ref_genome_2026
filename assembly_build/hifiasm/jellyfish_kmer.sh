#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=180G
#SBATCH -p common
#SBATCH -c 14

#Set variables from bash command
OUTPUT_PREFIX=${2}
INPUT_GZ=${1}

#Activate conda env
source miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#Run jellyfish kmer analysis, call with jellyfish_kmer.sh INPUT_FILE_PATH OUTPUT_FILE_PATH_PREFIX
jellyfish count -C -m 31 -s 10G -t 10 -o ${OUTPUT_PREFIX}.jf \
	<(zcat ${INPUT_GZ})

jellyfish histo ${OUTPUT_PREFIX}.jf > ${OUTPUT_PREFIX}.histo
