import re
from collections import defaultdict

table = snakemake.input.table
pfam_file = snakemake.input.pfam
output = snakemake.output.priority_table5

pfam_counts = defaultdict(int)

with open(pfam_file) as f:
    for line in f:

        if line.startswith("#"):
            continue

        cols = line.split()

        if len(cols) < 6:
            continue

        if cols[5].startswith("PF"):
            library = cols[0]

            library = re.sub(r"#.*", "", library)

            pfam_counts[library.lower()] += 1

with open(table) as fin, open(output, "w") as fout:

    header = fin.readline().rstrip()
    fout.write(header + "\tPfam_hits\n")

    for line in fin:
        cols = line.rstrip().split("\t")

        library = cols[0]

        key = re.sub(r"#.*", "", library).lower()

        count = pfam_counts.get(key, 0)

        fout.write(
            "\t".join(cols) + f"\t{count}\n"
        )
