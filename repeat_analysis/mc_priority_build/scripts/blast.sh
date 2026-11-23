#!/bin/bash

QUERY=${1}
OUTPUT=${2}
DATABASE=${3}
DATABASE_DIR=${4}

cd ${DATABASE_DIR}

echo "starting blast"
date

blastn -query ${QUERY} -db ${DATABASE} -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen" -out ${OUTPUT}

echo "blast finished"
date
