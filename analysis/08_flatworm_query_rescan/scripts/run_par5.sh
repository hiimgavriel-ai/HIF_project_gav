#!/bin/bash
export PATH=/opt/conda/bin:$PATH; which python tblastn miniprot; mkdir -p out
date
cat genomes_parasite5.tsv | xargs -P 5 -L 1 bash one.sh
date
for s in out/*/status.txt; do cat $s; done
