import subprocess
import tempfile

table = snakemake.input.priority_table
fasta = snakemake.input.fasta
outfile = snakemake.output.priority_table2

libraries = []
with open(table) as f:
    header = f.readline().rstrip()

    for line in f:
        cols = line.rstrip().split("\t")
        libraries.append(cols[0])

with tempfile.NamedTemporaryFile(mode="w", delete=False) as id_file:
    for lib in libraries:
        id_file.write(lib + "\n")
    id_file_path = id_file.name

result = subprocess.run(
    [
        "seqkit",
        "grep",
        "-f",
        id_file_path,
        fasta
    ],
    capture_output=True,
    text=True,
    check=True
)

length_result = subprocess.run(
    [
        "seqkit",
        "fx2tab",
        "-n",
        "-l"
    ],
    input=result.stdout,
    capture_output=True,
    text=True,
    check=True
)


lengths = {}
for line in length_result.stdout.splitlines():
    name, length = line.split("\t")
    lengths[name] = length

missing = [lib for lib in libraries if lib not in lengths]

if missing:
    raise ValueError(
        "The following libraries from the priority table "
        "were not found in the FASTA:\n"
        + "\n".join(f"  {lib!r}" for lib in missing)
    )

with open(table) as fin, open(outfile, "w") as fout:
    header = fin.readline().rstrip()
    fout.write(header + "\tLength\n")

    for line in fin:
        cols = line.rstrip().split("\t")
        library = cols[0]

        fout.write(
            "\t".join(cols) + "\t" + lengths[library] + "\n"
        )
