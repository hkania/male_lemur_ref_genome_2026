
cluster80 = snakemake.input.cluster_table_80
cluster95 = snakemake.input.cluster_table_95
rd80 = snakemake.input.library_redun_list80
rd95 = snakemake.input.library_redun_list95
nr = snakemake.input.notrdun_list

output_file = snakemake.output.priority_table


clusters80 = {}
with open(cluster80) as f:
    next(f)
    for line in f:
        cols = line.rstrip().split("\t")
        clusters80[cols[0]] = cols[1]

clusters95 = {}
with open(cluster95) as f:
    next(f)
    for line in f:
        cols = line.rstrip().split("\t")
        clusters95[cols[0]] = cols[1]

with open(output_file, "w") as out:
    out.write("Library\tRedundancy_Level\tCluster\n")

    with open(rd80) as f:
        for line in f:
            library = line.strip()
            if library:
                out.write(f"{library}\t80\t{clusters80[library]}\n")

    with open(rd95) as f:
        for line in f:
            library = line.strip()
            if library:
                out.write(f"{library}\t95\t{clusters95[library]}\n")

    with open(nr) as f:
        for line in f:
            library = line.strip()
            if library:
                out.write(f"{library}\tNR\tNA\n")
