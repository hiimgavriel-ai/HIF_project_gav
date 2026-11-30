# 05 - VHL genome rescan (reviewer round 3)

**Why.** Fig. 2a originally counted VHL only from annotated proteomes (12/109). Genome-only trematodes
were never scanned for VHL, although the Q10 relic search had already hit VHL in several of them.

**What.** tBLASTn of 6 trematode VHL queries against the genomes of *Cardicola forsteri*, *Diplostomum
huronense*, *D. indistinctum*, *Pleurogonius malaclemys*, *Echinostoma caproni* (+ *Phyllodistomum umblae*
model from Q17). Trematoda sp. TTU-O2C/O2S: no hits, but assemblies too fragmented (contig N50 ~8 kb) -> "not detected".

**Result.** VHL found in all 6 (E = 5e-13 to 4e-30; no premature stops). In the 165-protein VHL tree
(Q.INSECT+R7, 1000 UFBoot) all 18 flatworm VHLs form one clade (SH-aLRT/UFBoot 99.9/100); placements match
species relationships (Echinostoma+Fasciola 99.1/100; Pleurogonius+Calicophoron 88.6/91; Diplostomum pair 95.3/100).
**VHL = 18/109** (was 12). VHL extends into Diplostomida (Aporocotylidae, Diplostomidae) and Gorgoderidae,
where EGLN is absent -> EGLN and VHL were lost independently.

**Echinostoma contamination check.** VHL exons on two contigs are 74-80 % nt identical to the *Fasciola
hepatica* VHL locus (JXXN02002461) -> genuine *E. caproni* sequence, not *Fasciola* contamination.

Files: `run_vhl_genome_rescan.sh`, `vhl_queries.faa`, `*.tbn2.tsv` (raw hits incl. aligned subject seq),
`genome_VHL_6seqs.faa`, `VHL_genome_calls_update.csv`, `echinostoma_vhl_contigs.fna`.
Tree inputs/outputs live in `figures/figure2_vhl_egln/` (`VHL_taxon_panel_165.csv`, `VHL_165.trim.aln`, `VHL_165.treefile`).
