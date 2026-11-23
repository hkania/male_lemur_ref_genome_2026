#!/usr/bin/env python3

input_file = snakemake.input.cluster_table
out_file = snakemake.output.library_redun_list
out_file2 = snakemake.output.notrdun_list
out_file3 = snakemake.output.redun_list_all
out_file4 = snakemake.output.curated_redun_list

with open(input_file) as f, \
     open(out_file, "w") as redundant_uncurated, \
     open(out_file2, "w") as nonredundant_uncurated, \
     open(out_file3, "w") as all_redundant, \
     open(out_file4, "w") as clustered_redundant:
    next(f)

    for line in f:
        cols = line.rstrip().split("\t")

        library = cols[0]
        curated_flag = cols[2]
        cluster_size = int(cols[5])

        if cluster_size > 1:
            all_redundant.write(library + "\n")

        if curated_flag == "NO" and cluster_size > 1:
            redundant_uncurated.write(library + "\n")

        if curated_flag == "NO" and cluster_size == 1:
            nonredundant_uncurated.write(library + "\n")

        if curated_flag == "YES" and cluster_size > 1:
            clustered_redundant.write(library + "\n")
