# bHLH-PAS / HIF-pathway analysis pipeline (code)

Order: 01 proteome calls -> 02 genome calls -> 03 merge+family tree -> 04 lophotrochozoan verification.
`genome_parse.py` is imported by step 02.

**Inputs** (artifacts): bhlhpas_refpanel.faa (27 refs, 8 families), foundation/domains.hmm
(Pfam bHLH PF00010 + PAS PF00989/PF08447/PF13426 + HIF-specific), taxon_table_full.csv (109 panel),
proteome_calls.csv (prior HIF/EGLN/VHL/ADO), NCBI datasets REST for sequences.

**Tools**: blast+ 2.17 (blastp/tblastn/makeblastdb/blastdbcmd), hmmer (hmmscan),
miniprot, mafft 7.526, trimal 1.5, iqtree 3, biopython, dendropy.

**Key method choices**
- Family assignment = best panel hit with decoy margin (second-family/top-family bits < 0.90),
  then confirmed by monophyletic-clade membership on the ML tree.
- Genomes streamed (download->tblastn-fast prefilter->miniprot on hit contigs +/-30kb->delete)
  to bound disk/RAM; FTP .fna.gz fallback for 2-3 GB polyclad genomes.
- HIFalpha scored loci (n=4) group with NPAS, not HIFalpha refs -> HIFalpha absent in all 109.
- CLOCK/PER lost; BMAL/NPAS = divergent ARNT-family paralog (orthology unresolved) after
  lophotrochozoan-anchored re-analysis.

This bundle documents the pipeline logic; the committed call tables, trees and matrices are the
authoritative outputs (bhlhpas_presence_absence.csv, *_assignments.csv, *.treefile).
