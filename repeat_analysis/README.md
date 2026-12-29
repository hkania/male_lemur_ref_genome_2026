# Scripts for running SD and Sat Analyses Associated with the HopsII Manuscript
## Dependencies:
* windowmasker, included with ncbi blast (can use the blast_env.yaml file of this repository to build this with conda)
* bedtools (can use the eukaryotic_genome_assembly.yaml file of this repository)
* python3 environment, the one included with the eukaryotic_genome_assembly.yaml file of this repository should be good
* SEDEF (can install following the SEDEF online guidance, note that here everything is tuned to the specific cluster environment used by the author)
* Dependencies described in the earlgrey_smk directory

## Inputs
* Assembled haplotype FASTAs

## Outputs
* `2.5.5.80.10.50.2000.dat` files from TRF
* .bed files with filtered tandem repeats `{prefix}_trf_repeats_sz15.bed`
* .counts and .masked.intervals files from windowmasker
* .bed file with masked regions from windowmasker
* repeatmasker outputs & a .bed file from repeatmasker
* Merged .bed with filtered repeats from TRF, windowmasker, & repeatmasker
* filtered segmental duplications .bed file `{prefix}.sd.final.filtered.bed` & associated collapsed version `{prefix}.sd.nonredundant.bed`
* filtered satellite .bed file `trf_sat.bed` & associated collapsed version `{prefix}.satellites.nonredundant.bed`
* callable sites FASTA file `{prefix}.callable_acgt.bed`
* Potential unplaced sex chromosome SDs & satellites `{out_prefix}_likely_sex_misassembled_contigs.tsv` & `{out_prefix}_unplaced_sat_candidates.tsv`
* Top 10 monomers per category of chromosome/sequence `trf_top_monomers_by_category.tsv`
* If elected, plot of where SDs and satellites are on specified chromosomes `{prefix}_sd_deciles.png`

## Steps

### 1. Run TE detection with Earl Grey as described within the earlgrey_smk folder & subsequent RepeatMasker sensitive run
* Once you have your non-redundant libray and have run RepeatMasker, you can continue!

### 2. Run TRF
> Requires TRF, here it mimics a module which is included on our HPC
* First, split your FASTA into chromosomes to speed up TRF, and place all unplaced scafolds into one file
  * Place all of these FASTA files into a directory, here called `trf_chunks`

```
# For a header file with all of the sequences in a FASTA file, you can do something like this with seqkit to generate your files
grep "CHR" headers.txt | while read -r chr; do
    seqkit grep -p "$chr" input.fasta > "trf_chunks/${chr}.fasta"
done

seqkit grep -r -v -p "CHR" input.fasta > trf_chunks/unplaced.fasta
```

* Then, run TRF

> This produces *.dat files for each chromosome.
```
# You can create a manifest of FASTA files like such
ls -d ${PATH_TO_CHUNK_DIR} > manifest.txt

# Then submit trf.sh
sbatch trf.sh {PATH_TO_CHUNK_DIR} {PATH_TO_OUTPUT_DIR} {PATH_TO_MANIFEST_FILE}
```

* Filter the TRF .dat files to include repeats >= 15bp periods to match methods done for other primate genomic investigations and place into one bed file for merging
```
awk '
  /^Sequence:/ { chr = $2 }
  /^[0-9]/ && NF >= 15 && $3 <= 15 { print chr "\t" ($1 - 1) "\t" $2 }
' *.dat > {prefix}_trf_repeats_sz15.bed
```

### 3. Run windowmasker
> Requires windowmasker in the ncbi_blast package, can you the ncbi_blast env yaml to build
```
sbatch windowmasker.sh {GENOME_PATH} {PREFIX}
```

### 4. Merge all bed files and softmask the genome for SD analysis
* First convert repeatmasker .out to .bed
```
awk '
  BEGIN { OFS="\t" }
  NR > 3 && NF >= 11 { print $5, $6 - 1, $7, $10, $11 }
' {GENOME}.fa.out > {PREFIX}_rm.bed
```

* Then, merge all 3 pipeline repeat files
```
cat <(cut -f1-3 {PREFIX}_wm.masked.bed) <(cut -f1-3 {PREFIX}_rm.bed) {prefix}_trf_repeats_sz15.bed | sort -k1,1 -k2,2n | bedtools merge -i - > {prefix}_all_repeats.merged.bed
```

* Then softmask
```
awk '/^>/ {print; next} {print toupper($0)}' {prefix}.fa > {prefix}.upper.fa
bedtools maskfasta -soft -fi {prefix}.upper.fa -bed {prefix}_all_repeats.merged.bed -fo {prefix}.softmasked.fa
```

### 5. Perform SD analysis
> Requires SEDEF downloaded and made, can try to make it in the provided SEDEF_ENV, but this was tailored to our cluster
```
sbatch sedef_analysis.sh {PATH_TO_SEDEF_PROGRAM_DIRECTORY} {GENOME_FASTA_PATH} {OUTPUT_DIR}
```

### 6. Perform comparison of SDs and Sats across chromosomes

```
# Generate a file with simple and satellite repeats called by RepeatMasker
awk 'BEGIN{OFS="\t"} $5 ~ /^(Satellite|Simple_repeat)/ {print $1, $2, $3}' {prefix}_rm.bed > {prefix}_rm_sat_simple.bed

# Combine with TRF calls ≤ 15bp
cat {prefix}_rm_sat_simple.bed {prefix}_trf_repeats_sz15.bed | sort -k1,1 -k2,2n | bedtools merge -i - > {prefix}_sat_and_simple.merged.bed

# Tag rows output by SEDEF with unique ID per line
awk 'BEGIN{OFS="\t"} !/^#/ {print $0, "SD_"NR}' final.bed > {prefix}_final.tagged.bed

# Filter out rows with ≥ 70% satellites as called by RepeatMasker or TRF in copy 1
awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $NF}' final.tagged.bed \
| bedtools coverage -a - -b {prefix}_sat_and_simple.merged.bed \
| awk '$NF > 0.70 {print $4}' > bad_ids.txt

# Append rows with ≥ 70% satellites as called by RepeatMasker or TRF in copy 2
awk 'BEGIN{OFS="\t"} {print $4, $5, $6, $NF}' final.tagged.bed \
| bedtools coverage -a - -b {prefix}_sat_and_simple.merged.bed \
| awk '$NF > 0.70 {print $4}' >> bad_ids.txt

# Sort the output
sort -u bad_ids.txt > bad_ids.unique.txt

# Keep pairs with ≤ 70% satellite overlap and ≥ 1kb length and ≥ 90% sequence identity
awk '
  BEGIN { OFS="\t" }
  NR == FNR { bad[$1] = 1; next }
  !($NF in bad) && $11 >= 1000 && $21 >= 0.90 {
    NF--; print
  }
' bad_ids.unique.txt final.tagged.bed > {prefix}.sd.final.filtered.bed

# Collapse pairs into non-redundant SD intervals
awk 'BEGIN{OFS="\t"} {print $1,$2,$3"\n"$4,$5,$6}' {prefix}.sd.final.filtered.bed \
| sort -k1,1 -k2,2n \
| bedtools merge -i - > {prefix}.sd.nonredundant.bed

# Extract RepeatMasker Satellite intervals
awk 'BEGIN{OFS="\t"} $5 ~ /^Satellite/ {print $1, $2, $3}' repeatmasker.bed > rm_sat.bed

# Extract TRF satellite arrays with period ≥10bp and length ≥500bp
awk '
  /^Sequence:/ { chr = $2 }
  /^[0-9]/ && NF >= 15 && $3 >= 10 && ($2 - $1 + 1) >= 500 { print chr "\t" ($1 - 1) "\t" $2 }
' *.dat > trf_sat.bed

# Merge into nonredundant satellite bed file
cat rm_sat.bed trf_sat.bed \
| sort -k1,1 -k2,2n \
| bedtools merge -i - > {prefix}.satellites.nonredundant.bed

# Remove gaps from analysis
python3 -c '
import sys, re
name, seq = None, []
for line in open(sys.argv[1]):
    if line.startswith(">"):
        if name:
            s = "".join(seq)
            for m in re.finditer(r"[Nn]+", s):
                print(f"{name}\t{m.start()}\t{m.end()}")
        name = line[1:].split()[0]
        seq = []
    else:
        seq.append(line.strip())
if name:
    s = "".join(seq)
    for m in re.finditer(r"[Nn]+", s):
        print(f"{name}\t{m.start()}\t{m.end()}")
' {prefix}.softmasked.fa > {prefix}.gaps.bed

cut -f1,2 {prefix}.softmasked.fa.fai > {prefix}.genome

bedtools complement -i {prefix}.gaps.bed -g {prefix}.genome > {prefix}.callable_acgt.bed

# Run the python script to summarize SDs (also calls potential X/Y chromosome SDs placed in autosomes or unplaced)
# Performs 1000 permutations to calculate p-values for each category's enrichment of base pairs
python3 summarize_features.py {prefix}.genome {prefix}.callable_acgt.bed {prefix}.gaps.bed {prefix}.sd.nonredundant.bed {prefix}_sd 1000

# Run the python script to summarize satellites
# 8 threads speeds up satellite analysis
python3 summarize_features_sat.py {prefix}.genome {prefix}.callable_acgt.bed {prefix}.satellites.nonredundant.bed {prefix}_sat 1000 8

# Run the python script to identify potential unplaced sex chromosome SDs
python3 classify_sex_interchrom.py {prefix}.genome {prefix}_sd_sex_interchrom_candidates.tsv {prefix}_sex

# Run the python script to identify potential unplaced sex chromosome satellites
python3 find_unplaced_sex_satellites.py {prefix}.genome {prefix}_rm.bed {prefix}_sex_all_partner_contigs.tsv {prefix}_unplaced_sex_sat {prefix}/*.dat

# Summarize top 10 monomers per category of chromosome/sequence
awk 'BEGIN{OFS="\t"} /^Sequence:/ {chr=$2} /^[0-9]/ {print chr, $1-1, $2, $3, $4, $14}' hap2/*.dat > hap2_trf_with_seq.bed # repeat for other haplotype
bash sats_telo.sh # edit variable .bed names in script!!
bash monomer_summary.sh {genome}_hap1.softmasked.fa.fai {genome}_hap2_softmasked.fa.fai # same results as with combining with RM sats/simples # edit variable .bed names in script!!

# Run the python scripts to plot the location of satellites and SDs
python3 plot_position_deciles.py {prefix}_sat_position_deciles.tsv {prefix}_sat_deciles.png
python3 plot_position_deciles.py {prefix}_sd_position_deciles.tsv {prefix}_sd_deciles.png
```
