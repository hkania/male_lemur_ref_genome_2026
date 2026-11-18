# Scripts for running hifiasm from raw pacbio hifi reads + hiC data
## Dependencies:
* pacbio environment (can use the pacbio.yaml file of this repository to build this with conda)
* eukaryotic genome assembly environment (can use the eukaryotic_genome_assembly.yaml file of this repository to build this with conda)

## Inputs
* Raw PacBio reads in .bam format with index bam.pbi file
* Raw HiC sequencing reads in fastq.gz format

## Outputs (names will depend on how you set them)
* readlength_plot.png: a plot with the sequencing read length distribution
* ${SAMPLE}.asm.hic.p_ctg.fa, ${SAMPLE}.asm.hic.hap1.p_ctg.fa, ${SAMPLE}.asm.hic.hap2.p_ctg.fa: assembly fasta files from Hifiasm run
* Gzipped versions of the above

## Getting Started
* You will need to make a directory labeled `scaffolding` in your location of choice! When you submit scripts, they will come from there!
  * `mkdir scaffolding`
* You will need to make a these directories inside of your scaffolding directory: scripts, log, outputs, inputs 
  * `mkdir -p scaffolding/scripts` 
  * `mkdir -p scaffolding/log`
  * `mkdir -p scaffolding/outputs` 
  * `mkdir -p scaffolding/inputs`
  * `mkdir -p scaffolding/stats`
* You will need to add the associated scripts to your scripts directory
* Before submitting any script, check to make sure that the #SBATCH commands of that script work for you. You should only need to edit these lines:
    * `#SBATCH -o log/{INSERT_FILE_NAME}.log`
      * Changing this will alter the log file that is generated for that script. Sometimes you will need to edit this multiple times for the same genome, for HAP1, HAP2, and the primary assembly. Those cases will be noted at the relevant steps below.
    * `#SBATCH -e log/{INSERT_FILE_NAME}.err`
      * Changing this will alter the error file that is generated for that script. Sometimes you will need to edit this multiple times for the same genome, for HAP1, HAP2, and the primary assembly. Those cases will be noted at the relevant steps below.
  * `#SBATCH --mail-user={INSERT_DUKE_EMAIL_ADDRESS}.edu`
    * Changing this will allow you to be notified once each script finishes so you can track the progress. Some scripts take quite a while to complete!

## Workflow Steps
### 1. First create symbolic links to the bam file and bam.pbi file in the scaffolding/inputs folder using something like `ln -s`
### 2. Then, while in the scaffolding folder, call the bam to fasta script with the bam file and output name variables
* Step 2 takes ~1-3hours
> _Note: Be sure to change the log file names in the script prior to running_

`sbatch scripts/bam2fasta.sh inputs/{sample}.bam {FULL_PATH}/scaffolding/outputs/{sample}`
> {sample} should be replaced with the sample's name, ie. {FULL_PATH}/scaffolding/outputs/SAMPLE

### 3. Then, while in the scaffolding folder call the jellyfish script to inspect the kmers
* Step 3 takes ~1.5hours
> _Note: Be sure to change the log file names in the script prior to running_

`sbatch scripts/jellyfish_kmer.sh outputs/{sample}.fasta.gz outputs/{sample}`

### 4. Then, while in the scaffolding folder call the lengthdist script to inspect the read lengths (can do simultaneously with jellyfish)
* Step 4 takes ~20 minutes
> _Note: Be sure to change the log file names in the script prior to running_

`sbatch scripts/lengthdist.sh outputs/{sample}.fasta.gz outputs/{sample}`

* Check your jellyfish results on Genomescope2.0 (online)

* Check the read length distribution to make sure it looks okay!

### 5. Then, add symbolic links to the HiC data into the scaffolding/inputs folders
* Extensions should be {sample}_HiC_R1.fastq.gz & {sample}_HiC_R2.fastq.gz

### 6. Then, once you check all of the stats, run hifiasm while in the scaffolding folder!
* Step 7 takes ~1 day
> _Note: Be sure to change the log file names in the script prior to running_

`sbatch scripts/hifiasm.sh outputs/{sample}.fasta.gz inputs/{sample}_HiC_R1.fastq.gz inputs/{sample}_HiC_R2.fastq.gz outputs/{sample}`

### 7. Then, generate the fastas
* Step 8 takes ~25 minutes hours
> _Note: Be sure to change the log file names in the script prior to running_

`sbatch scripts/hifi_gz.sh {FULL_PATH}/scaffolding/outputs/{sample}`

### 8. Then, zcat the fastas (in the scaffolding/outputs directory)
`cd {FULL_PATH}/scaffolding/outputs`

`zcat {sample}.asm.hic.p_ctg.fa.gz > {sample}.asm.hic.p_ctg.fa`

`zcat {sample}.asm.hic.hap1.p_ctg.fa.gz > {sample}.asm.hic.hap1.p_ctg.fa`

`zcat {sample}.asm.hic.hap2.p_ctg.fa.gz > {sample}.asm.hic.hap2.p_ctg.fa`
