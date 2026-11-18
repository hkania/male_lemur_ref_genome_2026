# Scripts and steps for running Pretext View from SALSA outputs
## Dependencies:
* pretext environment (can use the pretext.yaml file of this repository to build this with conda)
* samtools
* after_curation environment (can use the after_curation.yaml file of this repository to build this with conda)
* eukaryotic genome assembly environment (can use the eukaryotic_genome_assembly.yaml file of this repository to build this with conda)
* gfastats environment (can use the gfastats.yaml file of this repository to build this with conda)

## Inputs
* Scaffolded assembly files from SALSA
* Primary, hap1, and hap2 genome assembly .gz files from Hifiasm run

## Outputs (names will depend on how you set them)
* Manually curated assembly FASTA files

## Steps
> Be sure to follow the steps of the scaffolding README.md file if you want to follow these exact commands

### 1. Build the pretext map for each haplotype!
> _Note: Be sure to change the log file names in the script prior to running_
> `{FULL_PATH}` corresponds to where you `scaffolding` folder is housed.

`sbatch scripts/pretext.sh {FULL_PATH}/scaffolding/outputs/nomito/rep_dir/{name}_genome_hap2_nomito_rep1.bam {name}_genome_nomito_hap2 {FULL_PATH}`

`sbatch scripts/pretext.sh {FULL_PATH}/scaffolding/outputs/nomito/rep_dir/{name}_genome_hap1_nomito_rep1.bam {name}_genome_nomito_hap1 {FULL_PATH}`

`sbatch scripts/pretext.sh {FULL_PATH}/scaffolding/outputs/nomito/rep_dir/{name}_genome_P_nomito_rep1.bam {name}_genome_nomito_P {FULL_PATH}`

### 2. Generate the gap track and add to the pretext map.
```
# Run gfastats while in the folder with your nomito assembly fasta file.
gfastats {name}_hap1_nomito.fa -b gaps > {name}_hap1.gaps.bed
gfastats {name}_hap2_nomito.fa -b gaps > {name}_hap2.gaps.bed

# Add non-zero values to the final column of your gaps.bed file (necessary for injecting into pretext map for some odd reason).

awk 'BEGIN{OFS="\t"} {print $1,$2,$3,200}' {name}_hap1.gaps.bed > {name}_hap1.gaps.pretext.bed
awk 'BEGIN{OFS="\t"} {print $1,$2,$3,200}' {name}_hap2.gaps.bed > {name}_hap2.gaps.pretext.bed

# Inject the gaps file into your existing pretext map file.

conda activate pretext
module load samtools/1.14-rhel8
cat {name}_hap1.gaps.pretext.bed | PretextGraph -i {name}II_genome_nomito_hap1_map.pretext -n gap
cat {name}_hap2.gaps.pretext.bed | PretextGraph -i {name}II_genome_nomito_hap2_map.pretext -n gap
```
### 3. Download your map and when you open the map in PretextView you will find a tab in the menu called “extensions”. Your track named 'gap' will be here and you can load it.

### 4. After manual curation, generate the AGP within PretextView and upload to get the curated fasta with the following scripts
`sbatch scripts/agp_fasta.sh {FULL_PATH}/scaffolding/outputs/nomito/{sample}_hap1_nomito.fa {FULL_PATH}/scaffolding/{PATH_TO_HAP1_AGP_FILE} {FULL_PATH}/scaffolding/outputs/{sample}_hap1_curated.fa`

`sbatch scripts/agp_fasta.sh {FULL_PATH}/scaffolding/outputs/nomito/{sample}_hap2_nomito.fa {FULL_PATH}/scaffolding/{PATH_TO_HAP2_AGP_FILE} {FULL_PATH}/scaffolding/outputs/{sample}_hap2_curated.fa`
