
#!/usr/bin/env python3

import pysam
from collections import defaultdict

GFF = "GCF_040939455.1/genomic.gff"
GENOME = "GCF_040939455.1_M.murinus_Inina_mat1.0_genomic.fna"
UNMAPPED_FASTA = "nonRNA_unmapped_genes.fa"

OUTPUT = "unmapped_genes_CDS.fa"
MISSING = "genes_without_CDS.txt"


def parse_attributes(attribute_string):
    attributes = {}
    for item in attribute_string.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attributes[key] = value
    return attributes

unmapped_genes = set()

with open(UNMAPPED_FASTA) as f:
    for line in f:
        if line.startswith(">"):
            header = line[1:].strip().split()[0]
            gene_id = header.split("::")[0]
            unmapped_genes.add(gene_id)

print(f"Unmapped genes: {len(unmapped_genes)}")

transcript_to_gene = {}
cds_features = defaultdict(list)

with open(GFF) as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.rstrip().split("\t")

        if len(fields) != 9:
            continue

        seqid, source, feature, start, end, score, strand, phase, attributes = fields

        attrs = parse_attributes(attributes)

        if feature in ("mRNA", "transcript"):
            transcript_id = attrs.get("ID")
            parents = attrs.get("Parent", "").split(",")

            if transcript_id:
                for parent in parents:
                    transcript_to_gene[transcript_id] = parent

        elif feature == "CDS":
            parents = attrs.get("Parent", "").split(",")

            for parent in parents:
                cds_features[parent].append(
                    (seqid, int(start), int(end), strand)
                )

gene_transcripts = defaultdict(list)

for transcript_id, segments in cds_features.items():
    gene_id = transcript_to_gene.get(transcript_id)

    if gene_id in unmapped_genes:
        gene_transcripts[gene_id].append(
            (transcript_id, segments)
        )

genome = pysam.FastaFile(GENOME)

complement = str.maketrans(
    "ACGTNacgtn",
    "TGCANtgcan"
)


def reverse_complement(sequence):
    return sequence.translate(complement)[::-1]


missing_genes = []
extracted = 0

with open(OUTPUT, "w") as out:

    for gene_id in sorted(unmapped_genes):

        transcripts = gene_transcripts.get(gene_id, [])

        if not transcripts:
            missing_genes.append(gene_id)
            continue

        best_sequence = ""
        best_transcript = None

        for transcript_id, segments in transcripts:

            strand = segments[0][3]

            if strand == "+":
                segments = sorted(segments, key=lambda x: x[1])
            else:
                segments = sorted(
                    segments,
                    key=lambda x: x[1],
                    reverse=True
                )

            sequence_parts = []

            for seqid, start, end, segment_strand in segments:

                seq = genome.fetch(seqid, start - 1, end)

                if segment_strand == "-":
                    seq = reverse_complement(seq)

                sequence_parts.append(seq)

            sequence = "".join(sequence_parts)

            if len(sequence) > len(best_sequence):
                best_sequence = sequence
                best_transcript = transcript_id

        if best_sequence:
            out.write(f">{gene_id}|{best_transcript}\n")

            for i in range(0, len(best_sequence), 60):
                out.write(best_sequence[i:i+60] + "\n")

            extracted += 1

genome.close()

with open(MISSING, "w") as f:
    for gene in missing_genes:
        f.write(gene + "\n")

print(f"Genes with CDS extracted: {extracted}")
print(f"Genes without CDS: {len(missing_genes)}")
print(f"CDS FASTA: {OUTPUT}")
print(f"Missing gene list: {MISSING}")
