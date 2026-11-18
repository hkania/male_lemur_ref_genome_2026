#!/bin/bash

#SBATCH --mem=100G
#SBATCH -p scavenger
#SBATCH -c 40

#Build the full database
echo "Starting taxonomy database build"
date

./kraken2-build --download-taxonomy --db kraken_custom_db --threads 40 --use-ftp

echo "Finished with taxonomy database build"
date
