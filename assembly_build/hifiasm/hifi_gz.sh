#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --mem=100G
#SBATCH -p common
#SBATCH -c 35

#Set sbatch variable
SAMPLE=${1}

#Generate fastas and GZIP calling with INPUT_SAMPLE_PREFIX after the script w/sbatch
awk '/^S/{print ">"$2;print $3}' ${SAMPLE}.asm.hic.p_ctg.gfa > ${SAMPLE}.asm.hic.p_ctg.fa
gzip ${SAMPLE}.asm.hic.p_ctg.fa

awk '/^S/{print ">"$2;print $3}' ${SAMPLE}.asm.hic.hap1.p_ctg.gfa > ${SAMPLE}.asm.hic.hap1.p_ctg.fa
gzip ${SAMPLE}.asm.hic.hap1.p_ctg.fa

awk '/^S/{print ">"$2;print $3}' ${SAMPLE}.asm.hic.hap2.p_ctg.gfa > ${SAMPLE}.asm.hic.hap2.p_ctg.fa
gzip ${SAMPLE}.asm.hic.hap2.p_ctg.fa
