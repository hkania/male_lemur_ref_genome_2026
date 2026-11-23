# This directory contains scripts for running synteny with ntsynt and nucmer.

# Scripts for running syntney with ntsynt
## Dependencies:
* ntsynt (can use the ntsynt.yaml file of this repository to build this with conda)

## Inputs
* Genome assembly files in FASTA format
* Divergence estimate for block building (ntsynt has recommendations for doing so)

## Outputs (names will depend on how you set them)
* ntsynt outputs a lot of files. The one of most importance is `ntSynt.k24.w1000.synteny_blocks.tsv` if you run the program without a prefix

## Steps
### 1. Run ntsynt to generate synteny blocks
  > Requires ntsynt environment, make sure to change paths of FASTAs and update the -d param if you are using a different comparison (ntsynt has advice on how to set this)
* Run the `ntsynt_3.0.sh` script, named 3.0 after M.murinus, ntsynt is version 1.1.0
 ```
 sbatch ntsynt_3.0.sh
 ```

# Scripts and data for running syntney with nucmer
## Dependencies:
* mummer4 (can use the mummer4.yaml file of this repository to build this with conda)

## Inputs
* Two assembly files in FASTA format

## Outputs (names will depend on how you set them)
* .delta: raw nucmer output
* .filtered.delta: filtered numcer output
* .coords <- this is the file for downstream plotting!

## Steps
### 1. Run ntsynt to generate synteny blocks
* Run the `nucmer.sh` script
```
sbatch nucmer.sh {OUTPUT_DIRECTORY+OUTPUT_PREFIX} {REFERENCE_GENOME} {QUERY_GENOME}
```

### 2. Run the awk script to clean the coordinate file for R plotting in CIRCOS
```
awk -f clean_nucmer.awk {INPUT}.coords > {OUTPUT_FILE.coords}
```
