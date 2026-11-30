# This directory contains scripts for running the Y analyses versus human Y xsome and Mmur_4.0 X xsome.

# Scripts for running syntney with ntsynt
## Dependencies:
* conda env with the following:
  * python3 with argparse, gzip, re, collections
  * minimap2 (can use eukayotic_genome_assembly env)
  * miniprot (can use miniprot env)

## Inputs
* Genome Y assembly file in FASTA format
* Human Y assembly file
* Mmur_4.0 X assembly file
* Mmur_4.0 genome features in gtf.gz
* Human gencode.v50.annotation.gtf.gz
* Human gencode.v50.pc_translations.fa.gz

## Outputs (names will depend on how you set them)
* human_Y.faa (file with Y protein-coding genes)
* human_Y_on_Y.gff (miniprot results of human Y versus comparative genome Y)
* Y_vs_X.paf (minimap2 results of Mmur_4.0 X chromosome aligned to comparative genome Y)
* Y_vs_X_blocks.tsv (Y and X alignment blocks from summarize_Y_vs_X.py)
* PAR_candidates.bed (PAR candidate regions of comparative genome Y from summarize_Y_vs_X.py)
* PAR_region_merged.bed (from summarize_Y_vs_X.py)
* Y_human_orthologs.tsv (list of human orthologs in comparative genome Y from summarize_miniprot.py)
* Y_human_orthologs_in_PAR_region.tsv (list of human orthologs in putative PAR region from summarize_miniprot.py)
* Y_human_orthologs_outside_PAR.tsv (list of human orthologs outside putative PAR region from summarize_miniprot.py)
* human_PAR_genes_on_Y.tsv (list of human ortholog genes from summarize_miniprot.py)

## Steps
### 1. Run the Y pipeline
* Run the `ntsynt_3.0.sh` script
 ```
 sbatch run_Y_pipeline.sh
 ```
