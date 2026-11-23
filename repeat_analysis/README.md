# Snakemake for running repeat analysis to isolate non-redundant repeat sequences from EarlGrey annotation
> This snakemake is set up to run on a HPC with SLURM

## Dependencies:
* snakemake ≥ v9
* SLURM executor pluggin for snakemake within the same snakemake env
* downloaded repository mc_priority_build with included directories (download into EarlGrey output folder)
* repeat_analysis_Snakefile (downloaded into EarlGrey output folder)
* Pfam (see Pfam for downloading)

## Inputs
* Genome that was input to EarlGrey
* Remaining files are from within the output directories of EarlGrey
  > Tested on EarlGrey v.7.2.6. If using another version, check that the directories follow the same structure.
  
  > Important files are `consensi.fa.classified` from within the `{species}_RepeatModeler/RM_*` directory and the `-families.fa.strained` within the `{species}_summaryFiles` directory)

## Outputs (names will depend on how you set them)
* /cdhit80: directory containing outputs from comparison of sequences at the [80-80-80](10.1038/nrg2165) rule 
* /cdhit95: directory containing outputs from comparison of sequences at the [80-95-98](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0016526) rule for subfamilies
* /pfam: directory containing outputs from comparison of repeats to the Pfam database
* /priority_tables: directory containing priority tables and associated metadata for each repeat
* priority_fin.fa: This is the final FASTA containing the sequences which are not redundant with current TE libraries and should be considered as putative genome-specifc or species-specific repeats
* merged_primate_fasta_precdhit.fa: merged FASTA of EarlGrey repeats and curated primate repeats from RepBase
* merged_primate_fasta_precdhit_cln.fa: cleaned version of ^
* priority_prepfam: filtered FASTA for input to Pfam detection
* rm2header2table: initial table as developed from running `rm2_fams2table.pl` step

## Steps
### 1. After you have Pfam downloaded, and with an active snakemake environment
  > Requires Pfam download, snakemake ≥ v9, and mc_priority_build downloaded
* Run the snakemake!
 ```
 snakemake -s manual_curation_Snakefile --cores 1 --profile mc_priority_build/profile/ --conda-frontend conda --conda-prefix ~/.snakemake/conda -p --verbose --config ref_genome={full_path_to_genome_used_by_EarlGrey} pfam_dir={full_path_to_pfam_directory}
 ```
