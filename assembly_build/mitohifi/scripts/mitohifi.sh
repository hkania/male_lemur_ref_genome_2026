#!/bin/bash
#SBATCH --job-name=mitohifi
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=50G
#SBATCH --time=24:00:00

IN_FOLDER=${1}
READS=${2}
FASTA=${3}
GB=${4}
OUT_DIR=${5}

mkdir -p ${OUT_DIR}
cd ${OUT_DIR}

apptainer exec \
	--bind ${IN_FOLDER} \
	mitohifi.sif mitohifi.py \
	-r ${READS} \
	-f ${FASTA} \
	-g ${GB} \
	-t 32 \
	-o 2
