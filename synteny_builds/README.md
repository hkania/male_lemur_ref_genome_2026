# This directory holds subdirectories with associated scripts and data for generating the raw plots of synteny figures included in the final publication.

## Subdirectories:
* /data: publication-specific metadata necessary for plotting with ntsynt_viz (does not include FASTA files)
* /raw_plots: PNGs of the raw plots output from the visualization scripts
* /scripts: scripts for generating the synteny blocks and raw plots

# Scripts and data for running syntney and plotting with ntsynt and ntsynt_viz
## Dependencies:
* ntsynt (can use the ntsynt.yaml file of this repository to build this with conda)
* ntsynt-viz repository files (follow the instructions from the ntsynt-viz manual to download and compile the associated repository files, make sure you change the path in the plotting script to where the executables are location)

## Inputs
* A genome assembly file
* For visualizations:
  * fais.tsv: tab-separated file with the full fai paths relative to where ntsynt_viz will be run
  * names.tsv: tab-separated file with the name conversion and associated FASTA file
  * order.tsv: tab-separated file with the order of sequences to appear top to bottom in final synteny tracks

## Outputs (names will depend on how you set them)
* ntsynt outputs a lot of files. The one of most importance is `ntSynt.k24.w1000.synteny_blocks.tsv` if you run the program without a prefix
* ntsynt-viz produces a ribbon plot `ntSynt-viz_ribbon-plot_ribbon-plot.png` if you run the program without a prefix

## Steps
### 1. Run ntsynt to generate synteny blocks
  > Requires ntsynt environment, make sure to change paths of FASTAs and update the -d param if you are using a different comparison (ntsynt has advice on how to set this)
* Run the `ntsynt_3.0.sh` script, named 3.0 after M.murinus, ntsynt is version 1.1.0
 ```
 sbatch ntsynt_3.0.sh
 ```
### 2. Generate the plot
* Run the  `ntsynt_viz.sh` script to perform the taxonomy download
```
sbatch ntsynt_viz.sh {BLOCKS_PATH} {FAI_TSV_PATH} {NAME_CONV_PATH} {ORDER_TSV_PATH}
```
> Another option is to run the command outside of SLURM, as it does not take a crazy amount of time.
> Note that to subset chromosomes, you need to use the --keep flag
