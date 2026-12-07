# CHANGELOG - reviewer round 3 / manuscript drafting (30 Nov 2026)

## New analyses
- **Cross-phylum microsynteny** (`figures/supp_crossphyla_synteny/`, Fig. S2). *Opisthorchis* (Trematoda),
  *Lottia* (Mollusca), *Helobdella* (Annelida). Focal EGLN is 1:1 across all three, but 0 flanking genes are
  syntenic, even mollusc vs annelid -> microsynteny is **uninformative** at this depth (neither for nor against HGT).
- **VHL genome rescan** (`analysis/05_vhl_genome_rescan/`). Genome-only trematodes had never been scanned for VHL.
  Six VHLs recovered (*Cardicola*, 2x *Diplostomum*, *Phyllodistomum*, *Pleurogonius*, *Echinostoma*), all placed in
  the trematode VHL clade (99.9/100). **VHL: 12 -> 18/109.** *Echinostoma* checked for *Fasciola* contamination
  (74-80 % nt identity -> genuine).

## Corrected findings
- VHL is not confined to Plagiorchiida: it extends into Diplostomida (Aporocotylidae, Diplostomidae) and Gorgoderidae.
- EGLN (14/109, Plagiorchiida only) is a subset of VHL (18/109) -> **EGLN and VHL were lost independently**.
- *Echinostoma* is EGLN+/VHL+ (the old "EGLN+/VHL-" exception was a proteome-annotation gap).
- "EGLN intronless" softened to "coding sequence almost entirely in one ~1.27-kb exon" (*Opisthorchis* model has
  a small 3' exon).
- Microsynteny removed as evidence for vertical inheritance (now: AU tests + relative-divergence test).

## Figures changed
- **Fig. 2** (`figures/figure2_vhl_egln/`): VHL strip 18/109; VHL tree rebuilt with 165 proteins
  (`VHL_165.treefile`, `VHL_taxon_panel_165.csv`, `VHL_165.trim.aln`; `figure2_compose.py` updated).
  `Figure2_VHL_EGLN.png` and `Figure2_joined.png` regenerated. Panel c wording still to soften.
- **Summary figure, panel A** (`figures/summary_figure/`): gene-labelled Dollo loss markers (8 EGLN, 8 VHL losses:
  5 outside Trematoda for both; within Trematoda EGLN = Diplostomida stem, Microphallidae, Gorgoderidae;
  VHL = Schistosomatidae, Clinostomidae, Microphallidae); VHL dots fixed; HIFa root marker fixed; legend/caption updated.

## Manuscript drafts (`manuscript/`)
- `Introduction_draft.md` (+ `refs_mbe.json`, Crossref-verified DOIs). Still says microsynteny supports vertical
  inheritance -> needs the same edit as Results.
- `Results_draft.md`: Result 1 (Fig. 1) and Result 2 (Fig. 2, corrected).

## Still pending
- Fig. 2c wording; summary mosaic + Q8 reconstruction (update to VHL 18 if kept); VHL pocket analysis (add 5 VHLs if cited);
  abstract/intro text edits; add Kim et al. 2019 (Parasitology 146:176-186) to refs; optional CsHIF-1a placement.

# Round 4 (1 Dec 2026)
- **Fig. 3 combined** (`figures/figure3_combined/`): loss tree (a) + VHL/EGLN microsynteny (b, c), 180 mm, PDF/SVG/PNG + script.
  Dollo losses within Trematoda: EGLN (Diplostomida stem, Microphallidae, Gorgoderidae), VHL (Schistosomatidae,
  Clinostomidae, Microphallidae). Panel c recoloured; S. mansoni EGLN-window note added; no colons in panel text.
- **Fig. S4 Phyllodistomum EGLN relic** (`figures/figure3_egln_relic/`): re-runnable `figure_egln_relic.py`;
  44.6 % identity / 62 % similarity over 74 positions to D. dendriticum CAH8462522.1 (res. 239-309), 2 stops.
- **analysis/06_smansoni_egln_search/**: no EGLN remnant in 250 kb downstream of Smp_019760 (best E = 2.1; NCBI chr Z OU426848.1).
- **Fig. 2c** wording softened (single coding exon, ~1.27 kb).
- **manuscript/Manuscript_draft.md**: compiled Results (1-3, 5, 6; Result 4 pending) + legends (Figs 1, 2, 3, 5, S4) + new refs.

## Round 5 (2026-12-02)
- Fig 2 rebuilt as one vector figure (`figure2_vector.py`): no embedded title; SH-aLRT/UFBoot on trematode nodes (VHL 99.9/100, EGLN 100/100); heatmap key; panel c now shows C. sinensis and O. viverrini. EGLN is 2 exons (1,266 + 117/119 bp; 40/42-bp GT-AG intron) in both species, not single-exon; VHL 3 exons (105 + 247 + 152 bp) in both (`exon_coords.csv`).
- Fig 3a: Diplostomida topology from the Q3 163-gene tree + Olson et al. 2003; VHL now lost twice within Trematoda (Clinostomidae+Schistosomatidae branch; Microphallidae).
- Fig 4 (Fasciola scRNA/spatial) rebuilt (`figure4.py`): a = UMAPs, b = enrichment, c = odds ratios; no title.
- Supplementary S1-S6 finalised under `figures/supplementary/` (S1 in figure1_bhlhpas) as PDF/SVG/PNG, no embedded titles.
- `analysis/07_round5_checks/`: AU tests (EGLN 7-tree, VHL 4-tree, no-nematode), PMSF LG+C20+F+G, root-to-tip, Syndermata screen (26 genomes), published "HIFa" placement, P. umblae relic RAD-read support, microsynteny RBH, VHL pocket re-run.
- `data/Q1_absence_audit_trematoda.csv`, `data/Q8_ancestral_state_reconstruction.csv`: Cardicola/Diplostomum rows corrected.

## Round 6 — flatworm-query bHLH-PAS rescan, Fig 1 v2
- New `analysis/08_flatworm_query_rescan/`: all 109 genomes re-searched with flatworm queries (tBLASTn + miniprot), competitive locus calling, tree validation.
- Fig 1 panel a v2 (`figures/figure1_bhlhpas/Figure1_matrix_v2.png`, `data/bhlhpas_presence_absence_v2.csv`): upgrade-only merge, 91 cells changed. HIFa still 0/109. NPAS1/3 8 present (planarians), CLOCK 4 present (*Macrostomum*), BMAL 6 present (polyclads/proseriates), PER 2 tentative (free-living). No present NPAS1/3/CLOCK/BMAL or any PER in parasites.
- New `analysis/09_collaborator_claims_check/`: NPAS/CLOCK/PER claims checked (Schmidtea NPAS and Macrostomum CLOCK confirmed; Clonorchis NPAS and PER claims not supported).
- Panel b tree not yet updated.
