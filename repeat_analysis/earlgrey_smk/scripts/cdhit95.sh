#!/bin/bash

IN=${1}
OUT=${2}

#print data
echo "starting CD HIT on ${IN}"
date

#load required module
module load CD-HIT/4.8.1 #Duke-specific module, will have to edit if you are not using the Duke Compute Cluster

#run cdhit
cd-hit-est -i ${IN} -o ${OUT} -d 0 -aS 0.98 -c 0.95 -G 0 \
	-g 1 -b 500

#unload required module
module unload CD-HIT

#print data
echo "finished CD-HIT"
date
