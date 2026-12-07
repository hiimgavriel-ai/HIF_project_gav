# 08 — Flatworm-query genome rescan of bHLH-PAS families (all 109 species)

**Why.** The original Fig 1 screen used human queries for NPAS1/3, CLOCK and PER. A collaborator check
(see `../09_collaborator_claims_check/`) showed this missed a full-length NPAS1/3 gene in *Schmidtea
mediterranea* and CLOCK in *Macrostomum lignano*: flatworm PAS domains are too divergent for human
queries. All 109 genomes were therefore re-searched with flatworm queries for every family.

**Queries** (`scripts/queries.faa`, 25 proteins): planarian NPAS (SMEST047742001), SIM, ARNT, AHR;
*M. lignano* CLOCK (PAA52949.1), NPAS4-like (PAA75882.1), SIM, ARNT, BMAL-like; human NPAS1/3, CLOCK,
NPAS2, BMAL1, PER1-3, SIM1, ARNT, HIF1A, NPAS4; invertebrate PER (Drosophila, Capitella, Crassostrea,
Lingula). Domain coordinates of each query: `scripts/q.dom` (hmmscan, Pfam HLH/PAS models).

**Search** (`scripts/one.sh`; run on Modal, 16 CPU): NCBI datasets genome download → `makeblastdb` →
`tblastn -evalue 1e-3` → `miniprot -G 200k -N 5 --gff --trans`. Batches: 16 planarian/*Macrostomum*
genomes (`genomes.tsv`), 5 random parasites as pilot (`genomes_parasite5.tsv`, seed 2026), remaining 88
(`genomes_rest88.tsv`). All 109 completed. Raw per-species outputs: `raw/per_species_tblastn_miniprot.tar.gz`.

**Locus calling** (`scripts/call_loci.py`): HSPs merged per contig/strand within 30 kb; per query a
non-overlapping HSP chain; locus assigned to the family whose query scores highest (competitive
best-hit); records runner-up ratio and bHLH / PAS-A / PAS-B coverage of the winning query.
Output: `results/rescan_loci_*.csv`.

**Per-species calls** (`scripts/consolidate.py` → `results/calls_all109_raw.csv`): loci won by the
family (>=60 bits, runner-up ratio <=0.9) covering bHLH + PAS-A + PAS-B (PER: PAS-A + PAS-B) = present;
bHLH + one PAS = tentative; otherwise absent.

**Merge into Fig 1** (`scripts/build_matrix_v2.py` → `data/bhlhpas_presence_absence_v2.csv`):
*upgrade-only* — rescan can raise a call (absent→tentative/present) but never lower it, because genome
tBLASTn is less sensitive than the original proteome searches for divergent PAS domains (e.g. the S.
mediterranea SIM bHLH exon lies >30 kb from its PAS exons). 73 would-be downgrades are listed in
`results/rescan_downgrades_review.csv`, not applied. Overrides: *Macrostomum* NPAS ×4 = tentative
(tree-supported, PAS-B not detected); *Minona* BMAL not applied (ambiguous fragment, 19.3/20).
91 cells changed: `figures/figure1_bhlhpas/Fig1_v2_changed_cells.csv`.

**Tree validation** (IQ-TREE 3, ModelFinder, 1000 UFBoot + 1000 SH-aLRT):
- `trees/NPAS_flatworm_models_ML.treefile`: planarian NPAS models (S. nova, S. polychroa, Girardia,
  Diversibipalium) and *Macrostomum* ×4 models all inside NPAS1/3 clade (98.9/98); *Macrostomum*
  subclade 99.9/100; *M. lignano* PAA49893.1 stays with SIM (99.2/100).
- `trees/keyfamily_candidates_ML.treefile` (115 seqs, Q.PFAM+F+R6): BMAL full-length proteins of 3
  polyclads + 3 proseriates in BMAL node (88.3/97); proseriate CLOCK fragments in CLOCK node (82.8/81);
  *Hausera* and *Vannuccia* PAS fragments with PER (78.4/96, 81.6/90); *Prostheceraeus* and *Monocelis*
  NPAS fragments in NPAS1/3 node (93.2/96).

**Result (present / tentative, v1 → v2):** HIFa 0/0 → 0/0 (no candidate in any genome); NPAS1/3 0/12 →
8/15; CLOCK 0/0 → 4/3; BMAL 0/31 → 6/25; PER 0/0 → 0/2; ARNT 90/0 → 98/6; SIM 73/0 → 84/10;
AHR 71/0 → 90/11. No parasite has a present NPAS1/3, CLOCK or BMAL call, or any PER call.
ARNT/SIM/AHR upgrades are BLAST-competitive only (not tree-checked).
