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

## Round 7 (16-19 Dec 2026): VHL and EGLN outside trematodes, origin tests, catenulid check
**Species**
- *Americanaplana fernaldi* (GCA_036026455.1) removed: the assembly looks like a proseriate, not a planarian. The survey is now 108 species.
- *Benedenia humboldti* not scored for VHL/EGLN: too few conserved genes in the assembly. *Hausera hauseri* counted as a planarian.

**New results**
- `analysis/10_vhl_egln_genome_search/`: genomes searched with trematode, proseriate and polyclad queries. Proseriates have VHL and two EGLN copies (A and B);
  three polyclads have VHL. Totals are VHL 28 and EGLN 21 of 108. All calls from protein sets (43 species) were confirmed on the genome assemblies.
- **Corrects earlier rounds:** VHL and EGLN are not confined to trematodes. Losses are now 7 (EGLN) and 5 (VHL), 4 shared.
- `analysis/11_origin_tests/`: AU tests with both ancient gene types. These **replace** `analysis/07_round5_checks/au_tests/` and `supplementary_figures/AU_summary.csv`,
  which used alignments without proseriates and polyclads and did not separate the two gene types.
- `analysis/12_catenulid_transcriptome/`: HIFa, EGLN and VHL not detected in *Stenostomum brevipharyngium*; ARNT, SIM, AHR and ADO present.

**Figures and tables**
- Fig 1 redrawn for 108 species (`data/bhlhpas_presence_absence_108spp.csv`).
- Fig 2 redrawn (108 species). The VHL tree has 191 proteins and shows both VHL types; the EGLN tree has 198 proteins (two outgroups not drawn). PNG, PDF and SVG agree.
- Fig 3a redrawn, with trematode branching as in Methods; panels b and c unchanged. Old Fig 3 PDF and SVG removed.
- `data/Table_S2_topology_tests.csv` added (all AU tests).
- `data/vhl_egln_presence_absence_108spp.csv` added; `data/Table_S1_data_sources.csv` updated to 108 species.

**Still to do**
- `data/bhlhpas_presence_absence_v2.csv` and `data/taxon_accession_table.csv` are the older 109-species tables.
- Summary figure, Q4 and Q8 tables and `manuscript/` drafts predate this round.

## Round 8 (19 Dec 2026): domain check, outgroups, supplementary figures
- `analysis/13_egln_vhl_domains/`: all 28 flatworm VHLs have the beta-domain; all 14 trematode EGLNs lack the MYND zinc finger; proseriate copy B has it.
- `analysis/14_spiralian_outgroups/`: no HIFa in 26 rotifer and acanthocephalan genomes; HIFa in 2 of 30 gastrotrich genomes. **HIFa loss is not unique to flatworms, but it was not shared with gastrotrichs.** The manuscript no longer calls it the first phylum-wide case.
- Fig S3: *Phyllodistomum* label corrected (three premature stops). Fig S5: all 18 trematodes, proseriates and polyclads; pocket statistic recomputed with incomplete gene models masked. Fig S6: redrawn for spiralians. Old PDF and SVG versions of these three removed.

## Round 9 (20 Dec 2026): outgroup comparison removed, *Clonorchis* "HIF-1a" corrected
- Removed `analysis/14_spiralian_outgroups/` and Fig S6 (gastrotrich, rotifer and acanthocephalan comparison). The manuscript no longer uses them. The two gastrotrich HIFa sequences are partial and need confirmation. The files remain in the Round 8 commit (78dd52e).
- **Corrects Rounds 5 and 6:** the *Clonorchis sinensis* protein of Kim et al. (2019) was recorded as "HLH only". GenBank GAA56007.1 lacks part of the gene. The 340-aa version described by Kim et al. was rebuilt from GAA56007.1 and EST BB944613.1 and has bHLH, PAS-A and a partial PAS-B. It falls in the NPAS1/3 clade (SH-aLRT/UFBoot 99.9/85), not with HIFa. Files: `analysis/07_round5_checks/published_hifa/Kim2019_rebuilt_*`.
- The tree of the Song et al. (2022) sequences was rerun under LG+G4 (`published_hifa/B10_placement_LG_G4.treefile`), because the settings of the first run were not recorded. Same groups; the three SIM pairs now have 97.7-99.5/100.
- Key results in `README.md` updated for CLOCK, NPAS1/3, BMAL and PER.

---

# CHANGELOG - figure clarity pass (26 Dec 2026)

Addressing two of the PI's comments. No analysis was rerun and no finding changed; the numbers in both
figures are the same as before.

## Fig. 2 relaid out (`figures/figure2_vhl_egln/figure2_vector.py`)
The presence strips sat flush against the gene trees with nothing marking them as different objects, so the
strip read as though its rows were the tree's tips. They never were: 108 genomes sorted by clade against
191 (VHL) or 196 (EGLN) protein sequences from across the animals.
- An order-level cladogram now sits left of the strips, so the row order is read against a species topology.
  Same topology as Fig. 3a, rotated so that Monogenea + Cestoda precede Trematoda. Schematic, no branch lengths.
- Each clade's rows are banded behind its name and species count, so the label's extent is the block.
- The VHL and EGLN strips now sit together under that one cladogram, which also puts the two genes side by side.
- The gene trees moved right of a rule, under a header saying their tips are sequences, not the rows in a.
- Not-scored cells (*Benedenia humboldti*) now carry a visible outline; clade boundaries drawn heavier.
- **Panels renumber: a = cladogram + strips, b = VHL tree, c = EGLN tree, d = exons** (was a, b, c).
  The Results text and the Fig. 2 legend both need updating for this.

## Fig. 3b: *Cardicola forsteri* added
*Cardicola* (Aporocotylidae) is the closest VHL-bearing relative of the schistosomes, so its intact locus sits
directly above the empty one and the comparison becomes within-order.
- `figures/figure3_microsynteny/Q28_microsynteny_table.csv`: five *Cardicola* rows (3 VHL locus, 2 EGLN locus).
- `data/Q28_cardicola_locus_check.csv`: the tBLASTn evidence. On JAKXYG010000612.1 (189 kb), VHL lies
  9.1 kb from Smp_050570 and 7.4 kb from Smp_135560. EGLN gives no hit anywhere at E <= 1e-4.
- `figures/figure3_microsynteny/figure3_compose.py` and its PNG/SVG updated (standalone script).
- `figures/figure3_combined/Figure3_combined_with_Cardicola_draft.png`: the full page for discussion.
  **Composite, not submission-ready.** Panels a and c are the existing bitmap; only b is redrawn. Panels b and c
  of the published Fig. 3 were hand-labelled over `figure3_combined.py`'s output, so the gene names are not in
  any script. Rebuilding all three panels in code is still to do.

## Still outstanding
- tBLASTn detection calibration: how often the same search finds a gene that is genuinely present, at the same
  divergence. Fig. 3b,c rest on two bare E-values until that number exists.
- Whether *Cardicola* also belongs in Fig. 3c. It shares the Diplostomida-stem EGLN loss, so it confirms rather
  than adds.
- Fig. 2 cladogram needs the same citation Fig. 3a uses for the topology.
