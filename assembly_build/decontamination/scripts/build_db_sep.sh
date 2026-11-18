#!/bin/bash

#SBATCH --mem=300G
#SBATCH -p common
#SBATCH -c 40

TYPE=${1}

echo "Starting ${TYPE} database build"
date

./kraken2-build --download-library ${TYPE} --db kraken_custom_db --threads 40 --use-ftp

echo "Finished with ${TYPE} database build"
date
