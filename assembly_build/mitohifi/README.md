# Scripts for running decontamination with Kraken2
## Dependencies:
* mitohifi (use the instructions on mitohifi's github to run mitohifi with an Apptainer or Singularity)

## Inputs
* Reference mitochondrion fasta
* Reference mitochondrion gb file
* PacBio HiFi reads for sample to compare to the reference

## Outputs (names will depend on how you set them)
* Detailed on the mitohifi GitHub
  * The important ones for the final assembly are `final_mitogenome.fasta` and `final_mitogenome.gb` 

## Steps
### 1. Run mitohifi
  > Requires mitohifi .sif file following the instructions on the mitohifi github
  > Also, ensure you run the program in the same folder as the image and the reference .fa and .gb files. 
* Run the `build_db_sep.sh` script as many times as needed to get all of the sequences of interest
 ```
 sbatch mitohifi.sh {DIRECTORY_WITH_SIF_FILE} {PATH_TO_HIFI_READS} {NAME_OF_REF_FASTA} {NAME_OF_REF_GB} {OUTPUT_DIRECTORY}
 ```
