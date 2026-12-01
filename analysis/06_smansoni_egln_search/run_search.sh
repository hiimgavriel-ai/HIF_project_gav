#!/usr/bin/env bash
# EGLN remnant search downstream of Smp_019760 in S. mansoni (Fig. 3c annotation; Result on schistosome loci).
# Assembly: NCBI GCA_000237925.5, chromosome Z = OU426848.1 (coordinates differ from WBPS19 SM_V10).
set -euo pipefail
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=OU426848.1&rettype=fasta&retmode=text" > OU426848.1.fna
# 1) locate anchors (Smp_019760 = XP_018646456.1, Smp_132940 = XP_018646453.1): ~18.97-19.03 Mb
makeblastdb -in OU426848.1.fna -dbtype nucl -out zdb >/dev/null
tblastn -query anchors.faa -db zdb -evalue 1e-10 -outfmt "6 qseqid sseqid pident length evalue sstart send"
# 2) 250 kb window downstream of the last Smp_019760 exon (end 19,027,477)
python -c "from Bio import SeqIO;r=next(SeqIO.parse('OU426848.1.fna','fasta'));s=19027477;open('win.fna','w').write(f'>Z_{s}_{s+250000}\n{r.seq[s:s+250000]}\n')"
# 3) EGLN queries (C. sinensis H2KRL3, D. dendriticum CAH8462522.1, O. viverrini XP_009170894.1)
tblastn -query egln_q.faa -subject win.fna -evalue 100 -outfmt "6 qseqid sseqid pident length evalue bitscore qstart qend sstart send" > egln_vs_250kb_window.tsv
# Result: best E = 2.1 (20-aa background match); anchors recovered at E = 1e-83 / 1e-112 (positive control).
