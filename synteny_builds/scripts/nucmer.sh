#!/bin/bash
#SBATCH --job-name=nucmer_genome_align
#SBATCH --output=log/nucmer_%j.out
#SBATCH --error=log/nucmer_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --partition=common

#Load variables
OUT_PREFIX=${1}
REF_GENOME=${2}
QUERY_GENOME=${3}

mkdir -p ${OUT_PREFIX}

#Load mummer
source miniconda3/etc/profile.d/conda.sh
conda activate mummer4

#Run mummer
echo "Running nucmer"
date
nucmer -p ${OUT_PREFIX} ${REF_GENOME} ${QUERY_GENOME}

#Select 1:1 alignments
echo "Filtering alignments"
date
delta-filter -1 ${OUT_PREFIX}.delta > ${OUT_PREFIX}.filtered.delta

#Obtain readable coordinates
echo "Making human readable output"
date
show-coords -rcl ${OUT_PREFIX}.filtered.delta > ${OUT_PREFIX}.coords

#Finished!
echo "Completed!"
date
