#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=12G
#SBATCH -p scavenger
#SBATCH -c 1
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

#Set sbatch variables
STATS_DIR=${1}
FASTA=${2}
OUTPUT=${3}

#activate conda env
source miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#run ASM on hap1, call with STATS_DIR SAMPLE_PREFIX
cd ${STATS_DIR}

./asmstats ${FASTA} > ${OUTPUT}.asm.stats
