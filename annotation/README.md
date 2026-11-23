# Scripts for running gene annotation with Liftoff
> Note we chose liftoff because there is an exisiting gene annotation from a closely related genome (same species)

## Dependencies:
* liftoff (can use the liftoff.yaml file of this repository to build this with conda)

## Inputs
* Genome assembly FASTA with associated gene annotation in GFF3 or gtf
* Genome assembly to be annotated

## Outputs (names will depend on how you set them)
* unmapped_features: a list of features that failed to map with liftoff
* genome.gff3: a gff3 file of the new genome's gene annotation

## Steps
### 1. Run liftoff to generate gene annotation file
  > Requires liftoff environment
 ```
 sbatch liftoff.sh {REFERENCE_FASTA} {NEW_ASSEMBLY_FASTA} {REFERENCE_GFF} {OUTPUT_DIRECTORY_PATH} {SHORT_GENOME_NAME}
 ```
