#!/bin/bash

#SBATCH --time=1-0:00:00
#SBATCH --mem=10G
#SBATCH --partition=scavenger
#SBATCH --output=log/.out
#SBATCH --error=log/.err

source miniconda3/etc/profile.d/conda.sh
conda activate ntsynt

export PATH=/ntsynt/ntSynt-viz-1.1.2/bin:$PATH

BLOCKS=${1}
FAI=${2}
NAMES=${3}
ORDER=${4}

ntsynt_viz.py --blocks ${BLOCKS} --fai ${FAI} --name_conversion ${NAMES} --normalize --no-arrow --order ${ORDER}
#to include specific chromosomes, --keep {REF_NAME_IN_NAME_CONVERSION}:{CHROMOSOME_NAME} ...

#Specifics we did for our visualizaions:

#for chromosomes 24 & 28 --keep Mur_3.0:chr_24 Mur_3.0:chr_28
#for chromosomes 22 --keep Mur_3.0:chr_22
#for X --keep hops_hap1:chr_Y --order {ORDER_FILE_WITH_HOPS_HAP1_ON_TOP}
