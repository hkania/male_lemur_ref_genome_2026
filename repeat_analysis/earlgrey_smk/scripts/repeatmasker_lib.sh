#!/bin/bash

#SBATCH --mem-per-cpu=10G
#SBATCH -c 16
#SBATCH --output=log/.out
#SBATCH --error=log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --time=1-00:00:00

# Set variables
FASTA=${1}
LIBRARY=${2}
OUTDIR=${3}

mkdir -p ${OUTDIR}

# Load earlgrey with RepeatMasker and all Dfam partitions
source miniconda3/etc/profile.d/conda.sh
conda activate earlgrey7.2.6

RepeatMasker -s -xsmall -pa 16 -a -e rmblast \
	-dir ${OUTDIR} \
	-lib ${LIBRARY} \
	${FASTA}
