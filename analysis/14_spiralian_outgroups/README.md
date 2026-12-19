# 14 - HIF pathway genes in gastrotrichs, rotifers and acanthocephalans

Question: is HIFa loss confined to flatworms?

- **Gastrotrichs** (30 genomes: *Lepidodermella squamata* GCA_047495785.1 and 29 assemblies of Wallnoefer et al. 2026, doi 10.1016/j.ympev.2026.108601, Figshare 30686585): HIFa in 2 (*Pleurodasys incomptus*, *Neodasys* sp.), EGLN in 1 (*P. incomptus*), VHL in 21, ADO in 29. At least 43 of 45 marker genes in each genome. So HIFa was **not** lost before gastrotrichs and flatworms separated.
  - The two HIFa sequences are sisters (SH-aLRT/UFBoot 91.8/82) inside the HIFa family (87.9/93): `gastrotrich_HIFa_tree.treefile`.
  - HIFa-like hits in *Xenotrichula*, *Litigonotus* and *Musellifer* belong to a separate PAS gene (97.5/99) and are not counted.
  - Contamination: 18S of both samples matches published sequences of the same species or genus at 100%. Each has one COI. *Pleurodasys* also has traces of human DNA; its HIFa and EGLN are not human (at most 63% identical).
  - Limits: single worms with amplified DNA. The *Neodasys* HIFa exon has one in-frame stop that the reads (about 6) do not settle. *Pleurodasys* EGLN has lower read depth (3-8x) than most marker genes, and its exon with the second iron-binding histidine was not recovered.
- **Rotifers and acanthocephalans** (26 genomes): no intact HIFa, EGLN or VHL. ARNT in all 26. ADO in 15 of 26; absent from all 11 monogonont rotifers. At least 44 of 45 marker genes in each genome.
- Not counted: PAS fragments in *Echinorhynchus truttae* and three *Rotaria* species (family unresolved; the two tested in a tree do not group with HIFa); two *Didymodactylos carnosus* loci with a VHL beta-domain inside a longer cysteine-rich protein; MYND fingers and 2-oxoglutarate oxygenases that are not EGLN.

This replaces the calls in `analysis/07_round5_checks/syndermata/` (same conclusion, fewer queries, no ADO).

Method: tblastn (E < 1e-3) with `queries.faa`; each hit identified by its best matches in human, *Drosophila*, *Lingula*, *Lottia* and oyster proteomes (`rotifer_tblastn_hits.json`, `gastrotrich_tblastn.tsv`). Trees: MAFFT L-INS-i, trimAl -gt 0.5, IQ-TREE LG+G4, 1,000 UFBoot and SH-aLRT.

29 gastrotrich assemblies: tblastn (E < 1e-3, best reverse match of at least 40 bits) with human, fly and lophotrochozoan proteins from UniProt; reverse search against human and *Drosophila* Swiss-Prot plus *Lottia*, *Capitella*, *Magallana* and *Lingula* UniProt proteins. Fragments were added to the bHLH-PAS alignment with MAFFT --addfragments. Reads (SRR37348345, SRR37348349) were mapped with minimap2 -ax sr. The *L. squamata* details are in `Gastrotrich_HIF_pathway_check.csv`.
