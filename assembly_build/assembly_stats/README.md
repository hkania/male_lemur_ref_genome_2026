# Scripts for running assembly statistics on an assembly
## Dependencies:
* eukaryotic genome assembly programs (can use the eukaryotic_genome_assembly.yaml file of this repository to build this with conda)
* paqman (can use the paqman.yaml file of this repository to build this with conda)
* a directory holding the asmstats executable

## Inputs
* A genome assembly file
* Raw sequencing reads

## Outputs (names will depend on how you set them)
* .asm.stats: a file that includes basic assembly stats for scaffolds and contigs
* Outputs from paqman as listed on their manual and GitHub page
  * **summary_stats.tsv**: table of the general assembly quality metrics

## Steps
### 1. Generate basic assembly statistics
  > Requires the eukaryotic_genome_assembly conda environment
* Run the `asm.sh` script
 ```
 sbatch asm.sh {GENOME.fa} {OUTPUT_PREFIX}
 ```

### 2. Run paqman to get remaining stats (BUSCO, mercury, ...)
 > Requires the paqman conda environment
* Run the `paqman.sh` script to generate more levels of assembly quality assessment on PacBio HiFi data
```
 sbatch paqman.sh {GENOME.fa} {RAW_READS.fastq} {OUTPUT_DIRECTORY_PATH} {PATH_TO_PAQMAN_ENVIRONMENT_EXECUTABLES}
 ```
