#!/bin/bash

#SBATCH --time=1-0:00:00
#SBATCH --mem=50G
#SBATCH -c 4
#SBATCH --output=log/mm_hops2_mmur3.out
#SBATCH --error=log/mm_hops2_mmur3.err
#SBATCH --partition=scavenger
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu

HAP1=${1}
HAP2=${2}
OUTDIR=${3}
OUTPRE=${4}

mkdir -p ${OUTDIR}

source miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

echo "Aligning"
date

minimap2 -t ${SLURM_CPUS_PER_TASK} -acx asm5 --cs --eqx ${HAP1} ${HAP2} \
        > ${OUTDIR}/${OUTPRE}.sam

echo "Minimap2 alignment complete"
date
