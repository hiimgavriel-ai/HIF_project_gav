# Figure 1 — bHLH-PAS family erosion in flatworms
- `bhlhpas_tree_render.py` → renders `bhlhpas_family_tree.png` from `bhlhpas_family_tree.treefile`.
- `figure1_compose.py` → tiles `bhlhpas_matrix.png` (panel a) + `bhlhpas_family_tree.png` (panel b) → `Figure1_bHLHPAS.png`.
Inputs: `bhlhpas_family_tree.treefile`, `bhlhpas_matrix.png` (from analysis step 03).
Run: `python bhlhpas_tree_render.py && python figure1_compose.py`
