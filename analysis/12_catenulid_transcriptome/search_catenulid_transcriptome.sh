#!/usr/bin/env bash
# HIF-pathway search of the Stenostomum brevipharyngium reference transcriptome (Gasiorowski et al. 2023, zenodo 8239273, CC-BY 4.0).
# Needs blast, hmmer (with easel), TransDecoder 7.0.0 and curl. Same commands and cut-offs as the run of 19 Dec 2026.
set -euo pipefail
curl -sSfL -o t.fa.gz "https://zenodo.org/records/8239273/files/go_Sbre_v1.PCFL.fasta.gz"
echo "3b59498d53ab3fe7d6d44ac09d897565  t.fa.gz" | md5sum -c
gunzip -f t.fa.gz
U=https://rest.uniprot.org/uniprotkb
# queries: HIFa, ARNT, SIM, AHR, CLOCK, BMAL, NPAS1/3, NPAS4, PER, EGLN, VHL, FIH, ADO, OGFOD1, P4HA1, ELOB, ELOC, CUL2, EP300
Q=Q16665,Q99814,Q24167,P27540,O15945,P81133,P05709,P35869,O61543,O15516,O61735,O00327,O61734,Q99742,Q8IXF0,Q8IUM7,O15055,P07663
Q=$Q,Q9GZT9,Q96KS0,G5EBV0,V3ZSC5,H2KRL3,A0A4E0RDC5,P40337,V3ZNG3,Q9V3C1,X1ZB33,G7YT08,A0A4E0R522,Q9NWT6,Q96SZ5,Q8N543,P13674,Q15370,Q15369,Q13617,Q09472
curl -sSfL "$U/accessions?format=fasta&size=100&accessions=$Q" > q.fa
awk '{print ">" $1 "__flat" NR "\n" $2}' ../10_vhl_egln_genome_search/flatworm_queries_27.txt | sed '/^>/!s/\*/X/g' >> q.fa
# reference for the reverse search: human and fly Swiss-Prot plus Lottia, Capitella, Magallana and Lingula
curl -sSfL "$U/stream?format=fasta&query=reviewed:true+AND+(organism_id:9606+OR+organism_id:7227)" > ref.fa
for t in 225164 283909 29159 7574; do curl -sSfL "$U/stream?format=fasta&query=organism_id:$t" >> ref.fa; done
makeblastdb -in t.fa -dbtype nucl -out t; makeblastdb -in ref.fa -dbtype prot -out ref
tblastn -query q.fa -db t -evalue 1e-3 -seg yes -num_threads 8 -max_target_seqs 60 -outfmt '6 qseqid sseqid pident length qstart qend evalue bitscore' > hits.tsv
cut -f2 hits.tsv | sort -u > ids; awk 'NR==FNR{a[$1];next} /^>/{p=(substr($1,2) in a)} p' ids t.fa > hits.fna
blastx -query hits.fna -db ref -evalue 1e-3 -num_threads 8 -max_target_seqs 12 -outfmt '6 qseqid stitle pident length evalue bitscore qstart qend' > reverse.tsv
# completeness: BUSCO metazoa_odb10 profiles (954 genes) against six-frame ORFs, counted at each profile's own score cut-off
esl-translate -l 60 t.fa > orf.fa
# cat metazoa_odb10/hmms/*.hmm > busco.hmm; hmmsearch --cpu 8 -E 1e-5 --tblout busco.tbl -o /dev/null busco.hmm orf.fa
# predicted proteins
TransDecoder.LongOrfs -t t.fa -m 60 && TransDecoder.Predict -t t.fa
