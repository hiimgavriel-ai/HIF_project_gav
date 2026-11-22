# Figure 4 - VHL and EGLN expression in *Fasciola hepatica* (single cell + spatial)

**Message.** EGLN and VHL are both expressed in the adult fluke but occupy
contrasting cell-type niches, and their apparent co-occurrence is a
composition artefact that disappears once cell identity is controlled.

- **UMAP panels** - author annotation (15 cell types) + per-cell detection:
  EGLN in 354 / 19,581 cells (1.8%), VHL in 5,072 / 19,581 cells (25.9%).
- **(a) Cell-type transcript enrichment** - EGLN is strongly enriched in
  early/late vitellocytes (OE 13.9 / 19.3, FDR < 0.1) and depleted elsewhere;
  VHL is broadly expressed (OE near 1 across most types). Open circles =
  individual 10x libraries; diamond = geometric-mean OE; filled = FDR < 0.1.
- **(b) Resolution-dependent co-occurrence** - odds that an EGLN+ unit is also
  VHL+: Visium 55 um spots OR 2.15 (1.40-3.30) -> single cells / depth
  1.17 (0.92-1.49) -> single cells / depth + cell type + library
  0.87 (0.65-1.16). The spot-level signal is a cell-mixing artefact.

## Files
- `figure4_compose.py` - standalone renderer (matplotlib + pandas only).
- `Q27_umap_cells.csv` - per-cell UMAP coords, cell_type, library, EGLN/VHL counts.
- `Q15_celltype_enrichment.csv` - geometric-mean OE + FDR per gene x cell type.
- `Q15_per_library_OE.csv` - per-library OE per gene x cell type.
- `Q15_coexpression_by_resolution.csv` - OR + 95% CI at three resolutions.

## Reproduce
```bash
python figure4_compose.py      # writes Figure4_scRNA.png / .svg
```

> Note: this renderer was reconstructed from the saved Q27/Q15 tables (the
> original plotting script from the survey session was not retained). UMAP
> coordinates and cell-type labels are the authors'; the cell-type colour
> palette here is a generic qualitative map and may differ cosmetically from
> the original.
