# Figure 2 — VHL & EGLN retained only within Trematoda
`figure2_compose.py` builds the P/A strips + collapsed gene trees and tiles them (a=VHL, b=EGLN).
Inputs: taxon_table_full.csv, proteome_calls.csv,
        Q26_VHL_159.treefile + Q26_VHL_taxon_panel_159.csv,
        Q24_EGLN_176.treefile + Q24_taxon_panel_176.csv
To use the 210-taxon expanded-outgroup EGLN tree, swap its treefile + taxon panel in the
`render_collapsed(... "paralog", xcap=...)` call. Run: `python figure2_compose.py`

## Bundled source data (run from this folder)
- `taxon_table_full.csv`, `proteome_calls.csv` — 109-taxon calls.
- `Q24_EGLN_176.treefile` + `Q24_taxon_panel_176.csv` — EGLN tree (Q.INSECT+R7).
- `Q26_VHL_159.treefile` + `Q26_VHL_taxon_panel_159.csv` — VHL tree (Q.INSECT+R7).
```bash
python figure2_compose.py   # regenerates the VHL+EGLN figure from the bundled files
```
