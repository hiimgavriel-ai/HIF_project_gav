# Loss of the HIF oxygen-sensing pathway across Platyhelminthes

Code for the figures and analyses of the bHLH-PAS / HIF-pathway survey across 108 platyhelminths (*Americanaplana fernaldi* was removed in Round 7; see `CHANGELOG.md`).

## Layout
- `analysis/` — the calling + phylogenetics pipeline (run in order 01 → 04). See `analysis/README_analysis.md`.
- `analysis/10_vhl_egln_genome_search/`, `11_origin_tests/`, `12_catenulid_transcriptome/` — Round 7 analyses, each with its own README.
- `analysis/13_egln_vhl_domains/` — Round 8 analysis, with its own README.
- `figures/figure1_bhlhpas/` — Fig 1: bHLH-PAS presence/absence matrix + family tree (108 species).
- `figures/figure2_vhl_egln/` — Fig 2: VHL & EGLN presence/absence strips + collapsed gene trees (108 species).
- `figures/figure3_combined/` — Fig 3: loss tree + VHL/EGLN microsynteny.
- `figures/summary_mosaic/` — Summary panel B: HIF-pathway (HIFα/EGLN/VHL/ADO) mosaic (earlier 109-taxon version, superseded by Fig 3a).

## Key results
- **HIFα not found in any flatworm genome** (0/108; the 4 apparent genome hits group with NPAS, not HIFα), nor in the transcriptome of the catenulid *Stenostomum brevipharyngium*.
- **ARNT, SIM, AHR retained.** Full-length CLOCK (4 *Macrostomum*), NPAS1/3 (8 planarians) and BMAL (6 polyclads and proseriates) occur only in free-living species; some parasites have tentative partial hits. PER was found only as fragments in two free-living species.
- **VHL kept in 28 and EGLN in 21 of 108 species.** Some trematodes and all seven proseriates keep both, four trematodes and three polyclads keep VHL only. Neither was found in Cestoda, Monogenea, Tricladida or Macrostomorpha.
- **At least 7 EGLN and 5 VHL losses** (Dollo parsimony), 4 of them shared.
- **Origin of the trematode genes:** direct transfer from a snail host is rejected for VHL and disfavoured for EGLN; vertical descent and one older transfer cannot be told apart (`analysis/11_origin_tests/`).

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
