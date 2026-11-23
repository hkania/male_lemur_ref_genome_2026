import csv

table = snakemake.input.table
nonauto = snakemake.output.nonauto_table
auto = snakemake.output.auto_table

with open(table) as infile, \
     open(auto, "w", newline="") as with_out, \
     open(nonauto, "w", newline="") as without_out:

    reader = csv.DictReader(infile, delimiter="\t")

    fieldnames = reader.fieldnames

    with_writer = csv.DictWriter(with_out, fieldnames=fieldnames)
    without_writer = csv.DictWriter(without_out, fieldnames=fieldnames)

    with_writer.writeheader()
    without_writer.writeheader()

    for row in reader:
        pfam = row["Pfam_hits"].strip()

        if pfam and pfam.lower() not in {"na", "none", ".", "0"}:
            with_writer.writerow(row)
        else:
            without_writer.writerow(row)


