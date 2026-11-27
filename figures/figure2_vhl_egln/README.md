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

## Added (reviewer round 2) - gene architecture (panel c)
- `exon_structure.py` + `csin_exon_coords.csv` - exon/intron map of EGLN and VHL in
  *Clonorchis sinensis*. **EGLN is intronless (1 exon, 1.27 kb); VHL is multi-exon
  (3 exons, 9.6 kb).** Coordinates from projecting the C. sinensis EGLN (UniProt
  H2KRL3) and VHL (G7YT08) proteins onto GCA_003604175.2 with `miniprot --gff`
  (identity 99.8%). Output `FigS_exon_structure.png/.svg`.
  Interpretation: intronless EGLN = retrotransposition / intron loss, **not HGT**
  (host transfer already rejected: trematode EGLN is closer to annelid *Owenia*
  than to snails; AU rejects trematode-EGLN-in-Gastropoda).
- `compose_joined.py` - stacks Figure 2 (a,b) + panel c into `Figure2_joined.png`.
  Run `figure2_compose.py` then `exon_structure.py` then `compose_joined.py`.
