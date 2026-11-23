input_file = snakemake.input.priority_table2
output_file = snakemake.output.priority_table3

best = {}

with open(input_file) as f:
    header = f.readline().rstrip()

    for line in f:
        cols = line.rstrip().split("\t")

        library = cols[0]
        priority = cols[1]
        cluster = cols[2]
        length = int(cols[3])

        if priority == "NR":
            best[(library, "NR")] = cols
            continue

        key = (priority, cluster)

        if key not in best or length > int(best[key][3]):
            best[key] = cols

with open(output_file, "w") as out:
    out.write(header + "\n")

    for cols in best.values():
        out.write("\t".join(cols) + "\n")
