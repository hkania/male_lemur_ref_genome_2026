#!/bin/bash
#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 50
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

#SET SBATCH VARIABLES
GENOME_P=${1}
GENOME_H1=${2}
GENOME_H2=${3}

#Activate conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#Run BWA index, call using bwa.sh CONSENSUS_FASTA_PATH HAP1_FASTA_PATH HAP2_FASTA_PATH
echo "Indexing parent"
date
bwa index -a bwtsw ${GENOME_P}
echo "Finished parent"
date

echo "Indexing hap1"
date
bwa index -a bwtsw ${GENOME_H1}
echo "Finished hap1"
date

echo "Indexing hap2"
date
bwa index -a bwtsw ${GENOME_H2}
echo "Finished hap2"
date
