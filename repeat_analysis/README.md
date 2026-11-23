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

### 2. Reduce redundancy between haplotypes
> Requires CD-HIT
* Run `cdhit95.sh` to determine which repeats are shared between the haplotypes, then remove those that are redundant!
```
cat {PATH_TO_HAP1_priority_fin.fa} {PATH_TO_HAP2_priority_fin.fa} > {MERGED_HAPS.fa}
bash cdhit.sh {MERGED_HAPS.fa} {OUTPUT_PREFIX}
```

### 3. Combine the non-redundant repeats with Dfam/RepBase primate repeats before running RepeatMasker
> Requires earlgrey env with downloaded Dfam partitions
* First extract the primate sequences (change the env path to your env location)
```
# Use pfam to extract the curated primate FASTA
python3 miniconda3/envs/earlgrey7.2.6/share/RepeatMasker/famdb.py -i miniconda3/envs/earlgrey7.2.6/share/RepeatMasker/Libraries/famdb/ families \
  --format fasta_name \
  --include-class-in-name \
  --ancestors \
  --descendants \
  'Primates' > all_primates_rm_dfam39_repbase.fa
```
* Then, merge with new sequences from EarlGrey
```
# You will need to build a FASTA with the removed redundant repeat sequences from the haplotypes above
cat {NON_REDUNDANT_REPEATS.fa} {all_primates_rm_dfam39_repbase.fa} > {MERGED_FASTA_FOR_RM.fa}
```

### 4. Run RepeatMasker
> Requires earlgrey env with downloaded Dfam partitions
```
sbatch repeatmasker_lib.sh {GENOME_FASTA} {MERGED_FASTA_FOR_RM.fa} {OUTPUT_DIRECTORY_PATH}
```

