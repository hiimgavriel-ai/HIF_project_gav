#!/bin/bash
export PATH=/opt/conda/bin:$PATH
sp=$1; acc=$2; T=3
d=work_$sp; mkdir -p $d out/$sp; cd $d
for i in 1 2 3; do
  python -c "
import urllib.request,shutil,sys
u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$acc/download?include_annotation_type=GENOME_FASTA'
with urllib.request.urlopen(u,timeout=600) as r, open('g.zip','wb') as o: shutil.copyfileobj(r,o,1<<20)
" && python -c "import zipfile;zipfile.ZipFile('g.zip').extractall('.')" && break
  sleep 20
done
f=$(find . -name "*.fna" | head -1)
if [ -z "$f" ]; then echo "$sp DOWNLOAD_FAILED" > ../out/$sp/status.txt; cd ..; rm -rf $d; exit 0; fi
rm -f g.zip
makeblastdb -in $f -dbtype nucl -out db > /dev/null
tblastn -query ../queries.faa -db db -evalue 1e-3 -num_threads $T -max_target_seqs 50 \
  -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen sframe sseq" > ../out/$sp/tbn.tsv
miniprot -t $T -G 200k -N 5 --gff --trans $f ../queries.faa > ../out/$sp/mp.gff 2> ../out/$sp/mp.err
echo "$sp OK $(grep -c '>' $f) contigs" > ../out/$sp/status.txt
cd ..; rm -rf $d
