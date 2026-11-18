#!/bin/bash

#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 64
#SBATCH --time=6-00:00:00

OUT_FILE=${2}
IN_FILE=${1}
CLASS_OUT=${3}
UNC_OUT=${4}
REPORT=${5}
OUT_DIR=${6}

mkdir -p ${OUT_DIR}
#Run kraken to classify contaminants, post-MT removal
echo 'Running Kraken'
date

./kraken2 --db kraken_custom_db --threads 64 \
	--use-names --confidence 0.3 --output ${OUT_DIR}/${OUT_FILE} \
	--classified-out ${OUT_DIR}/${CLASS_OUT} --unclassified-out ${OUT_DIR}/${UNC_OUT} \
	--report ${OUT_DIR}/${REPORT} ${IN_FILE}

echo "Kraken finished"
date
