#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=35G
#SBATCH -p scavenger
#SBATCH -c 1

#Set variables from bash command, call with sbatch lengthdist.sh INPUT_FILE_PATH OUTPUT_FILE_PATH_PREFIX
OUTPUT_PREFIX=${2}
INPUT_GZ=${1}

#Activate conda env
source miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#Plot read length
python scripts/plot_fasta_length.py ${1} ${2}_readlength_plot.png
