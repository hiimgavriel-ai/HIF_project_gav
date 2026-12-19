# Figure 2 — VHL and EGLN in flatworms (current version, Round 7)
`python figure2_vector.py` → `Figure2.png`, `Figure2.pdf`, `Figure2.svg` (180 mm wide).

- **a, b** Presence strips for 108 species (VHL 28, EGLN 21, *Benedenia humboldti* not scored) beside the collapsed gene trees.
- **c** Exons of EGLN and VHL in *Clonorchis sinensis* and *Opisthorchis viverrini*.

Inputs, all in this folder: `figure2_presence_108spp.csv`, `VHL_191.treefile` + `VHL_taxon_panel_191.csv`,
`EGLN_198.treefile` + `EGLN_taxon_panel_198.csv`, `exon_coords.csv`. Alignments behind the trees: `VHL_191.aln`, `EGLN_198.aln`.
Trees: IQ-TREE 3.1.4, Q.INSECT+R7, 1,000 SH-aLRT and 1,000 ultrafast bootstrap replicates, seed 1. Needs matplotlib, pandas and dendropy.

The VHL tree includes both ancient VHL types. The bracket marks type 1, which nine molluscs and *Lingula* carry alongside type 2.

Everything below this line describes earlier versions (Figure2_VHL_EGLN, Figure2_joined, the 159/165/176-protein trees), kept for the record.
Its statements that the genes occur only in trematodes are out of date.

---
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
