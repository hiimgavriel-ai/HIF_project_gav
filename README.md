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


## Data availability
Source data for all figures is included in this repository:
- Per-figure inputs live in each `figures/<figure>/` folder (Figs 1–4 and the
  Summary figure regenerate from the bundled tables / treefiles).
- Cross-cutting result tables and the taxon↔accession pointer are in `data/`
  (see `data/README.md`).

Raw genome and proteome assemblies are **not** redistributed here; they are
public and cited by accession in `data/taxon_accession_table.csv`.

> Note on code: the `figures/*/` scripts regenerate each figure exactly from the
> deposited tables. The `analysis/` pipeline scripts document the survey method
> (proteome BLAST + HMMER calls, genome streaming + miniprot, MAFFT→trimAl→IQ-TREE);
> they are a cleaned reconstruction of the original workflow rather than the exact
> run scripts, so the authoritative, reproducible artefacts are the deposited
> result tables plus the figure scripts.
