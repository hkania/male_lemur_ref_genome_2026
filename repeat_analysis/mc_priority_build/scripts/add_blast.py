from collections import Counter
import csv

table=snakemake.input.table
output=snakemake.output.priority_table6
blast_file=snakemake.input.blast_file

counts = Counter()

with open(blast_file) as blast:
    reader = csv.reader(blast, delimiter="\t")

    for row in reader:
        if not row:
            continue

        library = row[0]
        counts[library] += 1

with open(table) as infile, \
     open(output, "w", newline="") as outfile:

    reader = csv.DictReader(infile, delimiter="\t")

    fieldnames = reader.fieldnames + ["Blast_hits"]
    writer = csv.DictWriter(outfile, fieldnames=fieldnames, delimiter="\t")

    writer.writeheader()

    for row in reader:
        hits = counts.get(row["Library"], 0)

        if hits >= 10:
            row["Blast_hits"] = hits
            writer.writerow(row)
