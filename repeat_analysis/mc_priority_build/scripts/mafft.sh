#!/bin/bash

#set variables
REF=${1}
CONS=${2}
MAFFT_DIR=${3}
SCRIPT_DIR=${4}

set -x

echo "PWD=$(pwd)"
echo "REF=${REF}"
echo "CONS=${CONS}"
echo "MAFFT_DIR=${MAFFT_DIR}"
echo "SCRIPT_DIR=${SCRIPT_DIR}"

#ls -lah "${SCRIPT_DIR}"
#ls -lah "${SCRIPT_DIR}/RMDL_curation_pipeline.pl"

cd ${MAFFT_DIR}
cp ${SCRIPT_DIR}/RMDL_curation_pipeline.pl .
#run perl script on priority elements
perl RMDL_curation_pipeline.pl ${REF} ${REF} ${CONS}

#list which ones did not continue through MAFFT
find ./aligned -empty -type f

rm *emp.out

# create output folder
mkdir final

# reshape files
cd aligned; for i in $(ls *.fa); do name=`ls $i | cut -f1 -d "."`; cat $i | perl -ne 'chomp;s/>\s+/>/;if(/>(\S+)/){$id{$1}++;$id2=$1;}if($id{$id2}==1){print "$_\n"}' >../final/$name.fa; done; cd ../
