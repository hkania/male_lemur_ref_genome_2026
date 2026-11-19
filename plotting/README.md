# This directory holds subdirectories with associated scripts and data for generating the raw plots of figures included in the final publication.

## Subdirectories:
* /data: publication-specific data necessary for plotting (synteny with ntsynt, circos with R, and Y chromosome schematic)
* /raw_plots: PDFs & PNGs of the raw plots output from the various plotting scripts
* /scripts: scripts for generating the raw plots

# Scripts and data for running syntney and plotting with ntsynt and ntsynt_viz
## Dependencies:
* For ntsynt tracks
  * ntsynt (can use the ntsynt.yaml file of this repository to build this with conda)
  * ntsynt-viz repository files (follow the instructions from the ntsynt-viz manual to download and compile the associated repository files, make sure you change the path in the plotting script to where the executables are location)

## Inputs
* For ntsynt tracks
  * fais.tsv: tab-separated file with the full fai paths relative to where ntsynt_viz will be run
  * names.tsv: tab-separated file with the name conversion and associated FASTA file
  * order.tsv: tab-separated file with the order of sequences to appear top to bottom in final synteny tracks
  * blocks.tsv: `ntSynt.k24.w1000.synteny_blocks.tsv` if you did not run the ntsynt program with a prefix

## Outputs (names will depend on how you set them)
* ntsynt-viz produces a ribbon plot `ntSynt-viz_ribbon-plot_ribbon-plot.png` if you run the program without a prefix

## Steps
### 1. Run ntsynt to generate synteny blocks
* Run the `ntsynt_3.0.sh` script in the `synteny_builds` folder, named 3.0 after M.murinus, ntsynt is version 1.1.0

### 2. Generate the plot
* Run the  `ntsynt_viz.sh` script to perform the taxonomy download
```
sbatch ntsynt_viz.sh {BLOCKS_PATH} {FAI_TSV_PATH} {NAME_CONV_PATH} {ORDER_TSV_PATH}
```
> Another option is to run the command outside of SLURM, as it does not take a crazy amount of time.
> Note that to subset chromosomes, you need to use the --keep flag

# Scripts and data for running syntney with nucmer
## Dependencies:
* For CIRCOs plots in R with nucmer:
  * R packages: circlize, dplyr, tidyverse,RColorBrewer, & grid

## Inputs
* For CIRCOs plotting
  * .coords file generated from running nucmer script workflow described in the `synteny_builds` folder
  * tsv files with lengths and names of chromosomes from all compared genomes, one for each genome

## Outputs (names will depend on how you set them)
* CIRCOS plot!

## Steps
### 1. Run nucmer to generate synteny blocks
* Run the nucmer workflow described in the `synteny_builds` folder

### 2. Run circos.R
> Adjust variables/script as necessary for other .coords comparisons

# Scripts and data for creating Y chromosome schematic (or another chromosome of interest)
## Dependencies:
* For Y chromosome schematic
  * R packages: dplyr, grid, & readxl

## Inputs
* For Y schematic:
  *  chromosome length
  *  table with genes, start and end positions, and categorization for colors (here X versus Y found) 

## Outputs (names will depend on how you set them)
* A chromosome schematic
  
## Steps
### 1. Identify genes in Y chromosome
* Run the y-gene identification workflow described in the `y_xsome` folder

### 2. Build table with important attributes for the genes
* Here it expects 4 columns: the gene name, start and end positions, and category

### 3. Run y_schematic.R
> Adjust variables/script as necessary for other chromosome comparisons
