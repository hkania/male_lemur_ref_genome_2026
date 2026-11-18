#!/bin/bash

#SBATCH --mem=500G
#SBATCH -p common
#SBATCH -c 40
#SBATCH --time=3-00:00:00

#Build the full database
echo "Starting full database build"
date

./kraken2-build --build --db kraken_custom_db --threads 40

echo "Finished with full database build"
date
