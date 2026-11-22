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
