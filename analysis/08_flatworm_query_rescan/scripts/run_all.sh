#!/bin/bash
export PATH=/opt/conda/bin:$PATH; which python tblastn miniprot; mkdir -p out
date
cat genomes.tsv | xargs -P 3 -L 1 bash one.sh
date
for s in out/*/status.txt; do cat $s; done
