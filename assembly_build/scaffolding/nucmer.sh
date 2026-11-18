#!/bin/bash

#SBATCH --job-name=name
#SBATCH --output=log/.out
#SBATCH --error=log/.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --partition=scavenger
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

#Set command line variables
OUT_PREFIX=${2}
QUERY_GENOME=${1}

#Set script variables
REF_GENOME=/hpc/group/yoderlab/hpk4/Eichler_HiFi/chromo/ncbi_dataset/data/GCA_040939455.2/Mmur4.0_cleaned_headers.fa

#Load mummer
source /hpc/group/yoderlab/hpk4/miniconda3/etc/profile.d/conda.sh
conda activate mummer4

#Run mummer calling nucmer.sh INPUT_FASTA OUTPUT_PREFIX_FILEPATH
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

#Put in a better human readable format
echo "Listing chromosomes to scaffolds"
date
awk 'NR > 5 {print $NF, $(NF-1)}' ${OUT_PREFIX}.coords | sort | uniq > ${OUT_PREFIX}.scaffold_to_chromosome.txt

#Finished!
echo "Done. Alignment summary saved to ${OUT_PREFIX}.coords and scaffold-chromosome mapping in ${OUT_PREFIX}.scaffold_to_chromosome.txt"
date
