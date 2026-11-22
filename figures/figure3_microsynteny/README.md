# Figure 3 - Microsynteny of the VHL and EGLN loci (Trematoda)

**Message.** In *Schistosoma mansoni* (ingroup, where EGLN and VHL are both lost),
the genes that flank VHL / EGLN in the three VHL/EGLN-retaining trematodes
remain in the neighbourhood while the focal gene itself is cleanly deleted:

- **VHL** - the two immediate flanking genes (`Smp_050570`, `Smp_137090`) sit
  directly adjacent in *S. mansoni*; the ~36.5 kb between them carries no VHL
  remnant (best tBLASTn E = 0.61).
- **EGLN** - the upstream block is conserved; the downstream side has rearranged.

## Files
- `figure3_compose.py` - standalone renderer (matplotlib only).
- `Q28_microsynteny_table.csv` - gene-level input table (79 rows). Columns:
  `species, locus, offset, gene_id, seqid, start, end, strand, sm_ortholog, sm_bits`.
  `offset` is position relative to the focal gene (0 = focal VHL/EGLN); genes are
  plotted in genomic order with arrow direction from `strand`.

## Colour key
- Focal gene: **VHL = teal**, **EGLN = orange**.
- Conserved flanking anchors are coloured by their *S. mansoni* ortholog
  (blue / olive / magenta; see per-panel legend).
- `no detected ortholog` = grey.

## Reproduce
```bash
python figure3_compose.py      # writes Figure3_microsynteny.png / .svg
```

> Note: this renderer was reconstructed from `Q28_microsynteny_table.csv`
> (the original plotting script from the survey session was not retained).
> It reproduces the published figure from the saved data.
