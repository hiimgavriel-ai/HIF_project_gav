**Current panel a (Round 7):** `python figures/figure1_bhlhpas/figure1_matrix_v2.py` from the repo root draws 108 species from `data/bhlhpas_presence_absence_108spp.csv`. The notes below describe earlier versions.

# Figure 1 — bHLH-PAS family erosion in flatworms
- `bhlhpas_tree_render.py` → renders `bhlhpas_family_tree.png` from `bhlhpas_family_tree.treefile`.
- `figure1_compose.py` → tiles `bhlhpas_matrix.png` (panel a) + `bhlhpas_family_tree.png` (panel b) → `Figure1_bHLHPAS.png`.
Inputs: `bhlhpas_family_tree.treefile`, `bhlhpas_matrix.png` (from analysis step 03).
Run: `python bhlhpas_tree_render.py && python figure1_compose.py`

## Bundled source data
- `bhlhpas_presence_absence.csv` — matrix source (109×8).
- `bhlhpas_family_tree.treefile` — newick for `bhlhpas_tree_render.py`.
- `bhlhpas_matrix.png`, `bhlhpas_family_tree.png` — the two panels stitched by `figure1_compose.py`.
Run `bhlhpas_tree_render.py` to regenerate the tree panel from the treefile; the matrix panel is provided as source (its original renderer was not retained).

## Added (reviewer round 2)
- `bhlhpas_tree_render_radial.py` - **radial/circular** rendering of panel b
  (same treefile, family-coloured wedges; AHR/NPAS labels hand-placed). Output
  `bhlhpas_family_tree_radial.png`. Alternative layout to the rectangular panel;
  final choice pending.
- `FigS_loci_placement.py` - supplementary analysis/figure establishing that the
  four 'HIFa'-scored loci **nest within NPAS at UFBoot 100**, not within the HIFa
  clade (walk-out from the loci: NPAS query -> NPAS reference -> SIM -> HIFa, every
  node 100). Output `FigS_HIFa_loci_placement.png`. Supports complete HIFa loss
  (the four candidates are NPAS paralogs / false positives).

## v2 (reviewer round 6) — flatworm-query genome rescan
- `figure1_matrix_v2.py` renders panel a from `data/bhlhpas_presence_absence_v2.csv` → `Figure1_matrix_v2.png`
  (bottom rows: present/tentative counts for v2 and, in grey, v1).
- `bhlhpas_presence_absence_v2.csv` (copy of `data/…_v2.csv`) and `Fig1_v2_changed_cells.csv` (91 cells, old→new + basis).
- Built by `analysis/08_flatworm_query_rescan/scripts/build_matrix_v2.py`; see that folder's README.
- Panel b (family tree) is NOT yet updated with the new NPAS/CLOCK/BMAL/PER sequences.
- Run from repo root: `python analysis/08_flatworm_query_rescan/scripts/build_matrix_v2.py && python figures/figure1_bhlhpas/figure1_matrix_v2.py`
