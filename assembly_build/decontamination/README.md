# Scripts for running decontamination with Kraken2
## Dependencies:
* ncbi blast (can use the blast_env.yaml file of this repository to build this with conda)
* Kraken2 repository files (follow the instructions from the Kraken2 manual to download and compile the associated repository files)

## Inputs
* A genome assembly file

## Outputs (names will depend on how you set them)
* Hardmasked genome: a hardmasked version of your genome made by dustmasker
* Classified sequences: a FASTA file with the scaffolds/contigs that are classified as contaminants
* Unclassified sequences: a FASTA file with the scaffolds/contigs that are not classified as contaminants
* Output: a long output file from Kraken2
* Report: a short report table listing how many sequences were classified and unclassified, and for those classified what taxonomic group they belong to

## Steps
### 1. Build your database inside of the same folder you set up the Kraken2 repository files
  > Requires Kraken2 repo download and compilation
* Run the `build_db_sep.sh` script as many times as needed to get all of the sequences of interest
 ```
 sbatch build_db_sep.sh {DATABSE OF INTEREST ex. bacteria}
 ```
* Run the  `taxonomy.sh` script to perform the taxonomy download
```
sbatch taxonomy.sh
```

* Finally run the `build.sh` script to finish the build
```
sbatch build.sh
 ```

### 2. Run the `decontam_a.sh` script
   > Requires ncbi blast environment
   * This will run dustmasker in the ncbi blast environment to produce a hardmasked genome for Kraken2 to analyze
```
sbatch decontam_a.sh {INPUT_GENOME} {OUTPUT_GENOME_NAME} {HARDMASKED_GENOME_NAME} {OUTPUT_DIRECTORY_PATH}
```

### 3. Run the `decontam_b.sh` script
   > Requires Kraken2 repo download and compilation
   * This will run Kraken2 to classify your sequences as contaminants or not
```
 sbatch decontam_b.sh {INPUT_GENOME_HARDMASKED} {OUTPUT_FILE.txt} {CLASSIFIED_OUTPUT.fa} {UNCLASSIFIED_OUTPUT.fa} {OUTPUT_REPORT.txt} {OUTPUT_DIRECTORY_PATH}
 ```
