#!/usr/bin/env bash
# Genome rescan for VHL in trematodes lacking an annotated proteome (reproduces analysis/05).
# Deps: curl, blast+ (makeblastdb, tblastn), mafft, trimal, iqtree2, python (pandas, biopython).
set -euo pipefail
for spec in "Cardicola_forsteri GCA_025895645.1_RMIT_Cforst_1.0" \
            "Diplostomum_huronense GCA_040967515.1_ASM4096751v1" \
            "Diplostomum_indistinctum GCA_040967495.1_ASM4096749v1" \
            "Pleurogonius_malaclemys GCA_056904315.1_ASM5690431v1" \
            "Echinostoma_caproni GCA_900618425.1_E_caproni_Egypt_0011_upd"; do
  set -- $spec; sp=$1; asm=$2; acc=${asm:0:15}
  curl -s -f -o g.fna.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/${acc:4:3}/${acc:7:3}/${acc:10:3}/$asm/${asm}_genomic.fna.gz"
  gunzip -f g.fna.gz; makeblastdb -in g.fna -dbtype nucl -out gdb >/dev/null
  tblastn -query vhl_queries.faa -db gdb -evalue 1e-3 \
    -outfmt "6 qseqid sseqid pident length evalue bitscore sstart send qstart qend sseq" -num_threads 8 > ${sp}.tbn2.tsv
  rm -f g.fna gdb.*
done
# Per species: best query/contig, non-overlapping HSPs concatenated in query order -> genome_VHL_6seqs.faa
# (Echinostoma: exons on UZAN01064457.1 [q2-44, q36-118] + UZAN01056457.1 [q119-168] joined, 167 aa;
#  Phyllodistomum umblae gene model from the Q17 VHL panel.)
# Tree: 159 UniProt VHLs (figures/figure2_vhl_egln/VHL_taxon_panel_165.csv) + 6 genome VHLs
#   mafft --auto base159.faa > base159.aln
#   mafft --addfragments genome_VHL_6seqs.faa --keeplength base159.aln > vhl165.aln
#   trimal -in vhl165.aln -out vhl165.trim.aln -gt 0.4          # 163 columns
#   iqtree -s vhl165.trim.aln -m Q.INSECT+R7 -B 1000 -alrt 1000 -T 8 -pre vhl165
