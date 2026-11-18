#!/bin/bash

#SBATCH -o log/.out
#SBATCH -e log/.err
#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 35
#SBATCH --mail-type=ALL
#SBATCH --mail-user=.edu
#SBATCH --time=4-00:00:00

#Set variables from command line
SRA=${1}
REF=${2}
HiC_R1=${3}
HiC_R2=${4}
LABEL=${5}
REP_LABEL=${LABEL}_rep1
DIR_PATH=${6}

#Set arima variables
RAW_DIR=${DIR_PATH}/scaffolding/outputs/nomito/raw_bams
FILTER=${DIR_PATH}/scaffolding/scripts/filter_five_end.pl
FILT_DIR=${DIR_PATH}/scaffolding/outputs/nomito/filtered_bams
COMBINER=${DIR_PATH}/scaffolding/scripts/two_read_bam_combiner.pl
STATS=${DIR_PATH}/scaffolding/scripts/get_stats.pl
MAPQ_FILTER=10
FAIDX=${DIR_PATH}/scaffolding/outputs/nomito/${REF}.fai
TMP_DIR=${DIR_PATH}/scaffolding/temp
PAIR_DIR=${DIR_PATH}/scaffolding/outputs/nomito/pair_dir
REP_DIR=${DIR_PATH}/scaffolding/outputs/nomito/rep_dir
CPU=32
picard=/hpc/group/yoderlab/jcs165/miniconda3/envs/picard/share/picard-2.18.23-0/picard.jar
OUTPUTS=${DIR_PATH}/scaffolding/outputs/nomito/picard

#Activate conda environment
source /hpc/group/yoderlab/jcs165/miniconda3/etc/profile.d/conda.sh
conda activate eukaryotic_genome_assembly

#Make directories if needed
mkdir -p ${OUTPUTS}
mkdir -p ${REP_DIR}
mkdir -p ${PAIR_DIR}
mkdir -p ${TMP_DIR}

#Run the script calling arima_b.sh NAME_OF_SAMPLE SAMPLE_FASTA HIC_TRIM_1 HIC_TRIM_2 LABEL

#Run the third step
echo "Running step 3a"
date
#3 pair reads & mapping qual filter
perl ${COMBINER} ${FILT_DIR}/${SRA}_1.bam ${FILT_DIR}/${SRA}_2.bam samtools ${MAPQ_FILTER} | samtools view -bS -t ${FAIDX} | \
	samtools sort -@ $CPU -o ${TMP_DIR}/${SRA}.bam -

echo "Running step 3b"
date
#Switch conda environments
conda activate picard
#3 add read group
java -Xmx4G -jar ${picard} AddOrReplaceReadGroups I=${TMP_DIR}/${SRA}.bam O=${PAIR_DIR}/${SRA}.bam RGID=${SRA} RGLB=${SRA} \
	RGSM=${LABEL} RGPL=ILLUMINA RGPU=none

#Run the fourth step
echo "Running step 4"
date

java -Xmx30G -XX:-UseGCOverheadLimit -jar ${picard} MarkDuplicates I=${TMP_DIR}/${SRA}.bam O=${REP_DIR}/${REP_LABEL}.bam \
	METRICS_FILE=${REP_DIR}/metrics.${REP_LABEL}.txt TMP_DIR=${TMP_DIR} ASSUME_SORTED=TRUE VALIDATION_STRINGENCY=LENIENT REMOVE_DUPLICATES=TRUE

#Switch conda environments
conda activate mapping_calling

echo "Running index and stats"
date

samtools index ${REP_DIR}/${REP_LABEL}.bam
perl ${STATS} ${REP_DIR}/${REP_LABEL}.bam > ${REP_DIR}/${REP_LABEL}.bam.stats

echo "Done with script."
date

