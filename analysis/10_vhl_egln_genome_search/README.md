# 10 — VHL and EGLN search of flatworm genomes
Queries: trematode, proseriate and polyclad VHL/EGLN, plus human and other invertebrate sequences. Related enzymes (P4HA1, OGFOD1, ADO) served as controls.

Method: tBLASTn (E ≤ 1, kept low-stringency on purpose) and profile HMM searches of six-frame translations, then a reverse search of every candidate.
A hit counts as EGLN only if it covers the catalytic domain. EGLN's MYND zinc finger alone matches many unrelated proteins.

| File | Contents |
|---|---|
| `results/EGLN_VHL_search_48_genomes.csv` | 48 species that had no protein set, scored on the genome, with counts of 45 conserved genes |
| `results/EGLN_VHL_search_43_genomes.csv` | 43 species first scored from protein sets; every earlier call was confirmed |
| `results/best_hits_43_genomes.json` | Best hits behind that table |
| `results/Schistosoma_planarian_recheck.csv` | Three schistosomes, the planarians and *Cardicola*, with positive controls |
| `queries_48_genomes.faa`, `conserved_genes_45.faa`, `flatworm_queries_27.txt` | Query sequences |
| `scripts/` | Search scripts. The 48-genome scripts need `eg_flat`, `eg_nonf`, `vhl_flat` and `vhl_nonf` HMMs built from the queries (mafft + hmmbuild) |

Two weak hits were ruled out. *Macrostomum lignano* "VHL" is a DNA tandem repeat. A 40-residue EGLN-like piece in *Cichlidogyrus casuarinus* has no
neighbouring exons, and partial copies of the same DNA sit on seven other contigs.
