# Loss of the HIF oxygen-sensing pathway across Platyhelminthes

Code for the figures and analyses of the bHLH-PAS / HIF-pathway survey across 109 platyhelminths.

## Layout
- `analysis/` — the calling + phylogenetics pipeline (run in order 01 → 04). See `analysis/README_analysis.md`.
- `figures/figure1_bhlhpas/` — Fig 1: bHLH-PAS 109×8 presence/absence matrix + family tree.
- `figures/figure2_vhl_egln/` — Fig 2: VHL & EGLN presence/absence strips + collapsed gene trees.
- `figures/summary_mosaic/` — Summary panel B: HIF-pathway (HIFα/EGLN/VHL/ADO) mosaic across 109 taxa.

## Key results
- **HIFα lost phylum-wide** (0/109; the 4 apparent genome hits group with NPAS, not HIFα).
- **CLOCK, PER lost**; **ARNT, SIM, AHR retained**; BMAL/NPAS = divergent ARNT-family paralog (unresolved).
- **VHL & EGLN retained only within Trematoda**, lost in Cestoda, Monogenea and all free-living flatworms.

## Inputs (not committed — large / external)
Each figure's README lists the exact input files it needs (treefiles, taxon panels, call tables).
Install Python deps with `pip install -r requirements.txt`; external aligners/tree tools listed there.
