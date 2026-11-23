import re

divergence_table = snakemake.input.divergence_table
table = snakemake.input.priority_table3
output = snakemake.output.priority_table4

divergence = {}

with open(divergence_table) as f:
    for line in f:
        cols = line.rstrip().split("\t")

        if len(cols) < 11:
            continue

        key = cols[2].lower()
        divergence[key] = (cols[8], cols[10])

with open(table) as fin, open(output, "w") as fout:

    header = fin.readline().rstrip()
    fout.write(header + "\tMean_Divergence\tMax_Divergence\n")

    for line in fin:
        cols = line.rstrip().split("\t")

        library = cols[0]

        key = library.lower()
        key = re.sub(r"#.*", "", key)

        if key in divergence:
            mean_div, max_div = divergence[key]
        else:
            mean_div, max_div = "NA", "NA"

        fout.write(
            "\t".join(cols) + f"\t{mean_div}\t{max_div}\n"
        )
