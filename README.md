# male_lemur_ref_genome_2026
**A repository for the analyses supporting the HopsII genome assembly and associated manuscript.**

## Contents
#### [Annotation](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/annotation)
> Scripts and basic workflow for running a Liftoff annotation of the genome using existing mouse lemur annotation data.
> Includes scripts for running a blast recovery analysis on unmapped Liftoff features

#### [Assembly Build](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/assembly_build)
> Scripts and basic workflows for each step of the assembly build, from initial data prep and hifiasm to manual curation.
> Includes scripts for running assembly quality statistics

#### [Envs](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/envs)
> Environment .yaml files for generating similar conda environments for all of the described analyses which use miniconda.

#### [Plotting](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/plotting)
> Scripts, basic workflow, and raw plots underlying figures within the associated manuscript.

#### [Repeat Analysis](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/repeat_analysis)
> Scripts and basic workflow for running an overall repeat analysis with EarlGrey, TRF, WindowMasker, and SEDEF
> Includes a subdirectory with a Snakemake workflow and scripts/data for taking EarlGrey outputs and generating a list of non-redundant TEs/repeat sequences to add to existing primate repeat data.

#### [Synteny Builds](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/synteny_builds)
> Scripts and basic workflows for completing synteny builds using ntsynt and nucmer.

#### [Y Xsome](https://github.com/hkania/male_lemur_ref_genome_2026/tree/main/y_xsome)
> Scripts and basic workflow for ocmpleting the Y chromosome analyses with human and existing mouse lemur X chromosome data.
