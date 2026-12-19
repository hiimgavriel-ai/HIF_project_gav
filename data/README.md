# Source data

Source data for every figure, plus the cross-cutting result tables behind the
main claims. Large raw inputs (genome/proteome assemblies) are **not** stored
here — they are public and referenced by accession in `taxon_accession_table.csv`.

## Where each figure's source data lives
| Figure | Source data | Location |
|---|---|---|
| Summary A (Spiralia) | curated states embedded in script (non-flatworm taxa from prior Spiralia data) | `figures/summary_figure/summary_figure.py` |
| Summary B (platy clades) | `bhlhpas_presence_absence.csv`, `Q8_ancestral_state_reconstruction.csv`, `Q1_absence_audit_trematoda.csv` | this folder |
| Fig 1 (bHLH-PAS) | `bhlhpas_presence_absence.csv`, `bhlhpas_family_tree.treefile` | `figures/figure1_bhlhpas/` |
| Fig 2 (VHL/EGLN) | `figure2_presence_108spp.csv`, `EGLN_198.treefile`+panel, `VHL_191.treefile`+panel, `exon_coords.csv` | `figures/figure2_vhl_egln/` |
| Fig 3 (microsynteny) | `Q28_microsynteny_table.csv` | `figures/figure3_microsynteny/` |
| Fig 4 (scRNA) | `Q27_umap_cells.csv`, `Q15_*` tables | `figures/figure4_scrna/` |

## Files in this folder
- `bhlhpas_presence_absence_108spp.csv` — **current bHLH-PAS calls** (108 species; Fig 1).
- `Table_S2_topology_tests.csv` — Table S2, all AU tests of VHL and EGLN origin.
- `vhl_egln_presence_absence_108spp.csv` — **current VHL and EGLN calls** (108 species; Figs 2 and 3a). Replaces the VHL/EGLN calls in the older tables below.
- `Table_S1_data_sources.csv` — Table S1, 108 species. *Americanaplana fernaldi* removed, *Hausera hauseri* listed under Tricladida (Round 7).
- `bhlhpas_presence_absence.csv` — 109 species × 8 bHLH-PAS families (HIFa, ARNT,
  CLOCK, BMAL, PER, SIM, AHR, NPAS), with per-family copy numbers and clade/data_type.
- `Q8_ancestral_state_reconstruction.csv` — Dollo/Fitch loss counts for EGLN and
  VHL under alternative root assumptions (basis for the Summary-B loss events).
- `Q1_absence_audit_trematoda.csv` — per-species assembly quality and recheck
  outcome for every trematode EGLN/VHL absence (basis for the gray "weak-assembly"
  coding).
- `Q4_nontrematode_EGLN_classification.csv` — classification of EGLN-like loci in
  non-trematode flatworms (decoy/fragment hits; confirms true absence).
- `taxon_accession_table.csv` — species ↔ genome/proteome accession, assembly
  level, and data source for all 109 taxa (the raw-data pointer).

**Superseded by Round 7:** `Q8_ancestral_state_reconstruction.csv` (loss counts are now 7 EGLN and 5 VHL) and
`Q4_nontrematode_EGLN_classification.csv` (proseriates do have EGLN). Kept for the record.
`bhlhpas_presence_absence_v2.csv` and `taxon_accession_table.csv` still list 109 species.

## Substitution models (for Methods)
- bHLH-PAS family tree: **LG+G4** (1000 UFBoot).
- EGLN tree (198 proteins, 2 of them outgroups) and VHL tree (191 proteins): **Q.INSECT+R7**. Origin tests also use LG+C20+F+G and LG+C60+F+G.
- Lophotrochozoan verification tree: **Q.INSECT+G4**.
