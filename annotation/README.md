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

# Scripts for running post Liftoff gene analysis

## Inputs
* Genome assembly FASTA with associated gene annotation in GFF3 or gtf
* Genome assembly to be annotated
* unmapped_features: a list of features that failed to map with liftoff

## Outputs (names will depend on how you set them)
* nonRNA_unmapped_genes.bed: bed file with unmapped gene locations in reference GFF
* nonRNA_unmapped_genes.fa: FASTA file with full unmapped genes sequences
* unmapped_genes_CDS.fa: FASTA file with coding sequences for unmapped genes
* 


### 1. Run python scripts to get bed file with unmapped features
> Requires python with re, urllib.parse
```
python grab_norna.py
# will make a bed file with the coordinates of unmapped gene features from the GFF used for liftoff, excluding unmapped features that are RNA and likely unresolvable in repeat regions
```

### 2. Get the FASTA coordinates
```
bedtools getfasta \
    -fi reference_genome.fa \
    -bed nonRNA_unmapped_genes.bed \
    -fo nonRNA_unmapped_genes.fa \
    -name \
    -s
```

### 3. Get the coding sequence
> Requires python with pysam and collections
```
python unmapped_protein_coding_extract_fasta.py
```

### 4. Run blast to find CDS in genome assemblies
> Note, you need to make blast databases for each of the genomes before running
```
# Example below
blastn -query unmapped_genes_CDS.fa -db hap2_db -out unmapped_nonRNA_hap2_blast.tsv -evalue 1e-10 -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore"  -max_target_seqs 10 -num_threads 16
```

### 5. Get information about genes that did not map and also did not have blast hits
> Requires python with pandas
```
python unmapped_query_coverage.py
python no_blasthits.py
```
