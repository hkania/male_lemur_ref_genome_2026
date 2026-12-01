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

### 3. Run minimap to get alignments for diversity statistic pi
```
sbatch minimap_for_pi.sh {HAP1_PATH} {HAP2_PATH} {OUTPUT_DIRECTORY_PATH} {OUTPUT PREFIX}
```

### 4. Convert SAM to PAF
```
paftools.js sam2paf {OUTPUTPRE}.sam > {NAME}.paf
```

### 5. Remove sex chromosomes and call variants
```
awk '$6 != "CHROMOSOME_X" && $6 != "CHROMOSOME_Y"' {NAME}.paf | sort -k6,6 -k8,8n | paftools.js call > variants_autosomes.txt
```

### 6. Generate pi
```
awk -f pi_calculation.awk variants_autosomes.txt
```
