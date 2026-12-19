# Figure 3 — loss tree + VHL/EGLN microsynteny (current version, Round 7)
`python figure3_update.py Figure3_panels_bc_source.png Figure3_combined.png`

- **a** Redrawn from the 108-species calls: 7 EGLN and 5 VHL losses (Dollo parsimony), 4 shared.
- **b, c** Unchanged. They are cut from `Figure3_panels_bc_source.png`, the hand-labelled figure committed on 16 Dec 2026.

The PDF and SVG were removed because they showed the old panel a. Branching within Trematoda follows the
163-gene tree and Olson et al. (2003); unresolved nodes are polytomies.

---
Earlier version:

# Figure 3 (combined) - loss tree + VHL/EGLN microsynteny

`python figure3_combined.py` -> `Figure3_combined.{pdf,svg,png}` (180 mm). Reads `../summary_figure/summary_figure.py` (tree, states, counts) and `../figure3_microsynteny/Q28_microsynteny_table.csv`. Layout/labelling only; losses by Dollo parsimony within Trematoda (EGLN: Diplostomida stem, Microphallidae, Gorgoderidae; VHL: Schistosomatidae, Clinostomidae, Microphallidae). Panel a sums to 107 spp. (2 unplaced Trematoda sp. omitted).
