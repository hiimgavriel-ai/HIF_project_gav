# 11 — Where did the flatworm VHL and EGLN genes come from?
AU tests of constrained trees (IQ-TREE 3.1.4). Both genes have two ancient types in invertebrates, and both types are in these alignments.

**Results:** `results/Origin_tests_VHL_EGLN.csv` (VHL, and EGLN with 126 proteins) and `results/Origin_tests_EGLN_196.csv` (EGLN with all 196 proteins; use these for EGLN).

- Direct transfer from a snail host to trematodes: rejected for VHL (p = 0.016 and 0.033). For EGLN, type 2 is rejected in all five new tests (p ≤ 0.021);
  type 1 is rejected with all 196 proteins (p ≤ 0.032) but not once fast-evolving lineages are removed (p = 0.071 and 0.082).
- Vertical descent and a single older transfer are both compatible with the data for both genes.
- Trematode EGLN groups with proseriate copy A (99.4/100). Descent from copy B is rejected (p ≤ 0.011).

| Alignment | Proteins | Models |
|---|---|---|
| `alignments/vhl191.aln` | 191 VHL | Q.INSECT+R7 |
| `alignments/egln196.aln` | 196 EGLN | Q.INSECT+R7, LG+C20+F+G, LG+C60+F+G |
| `alignments/egln174_nofast.aln` | 174 EGLN, without nematodes, tunicates, a leech and one mite | Q.INSECT+R7, LG+C20+F+G |
| `alignments/egln126.aln`, `egln114_nofast.aln` | Earlier, thinned sets | Q.INSECT+R7, LG+C20+F+G (126 only) |

`constraints/` holds one constraint tree per scenario, `trees/` the best tree found for each (`_s1`, `_s2` are independent starts) and `au_reports/` the IQ-TREE reports.
Tree order in the 196 reports: ml, vert_loose, vert_type1_lopho, oldHGT_gastropod, oldHGT_mollusc, hostHGT_type1_gastropod, hostHGT_type2_gastropod,
all_flatworm_EGLN_one_gene, trematodes_from_copyB, trem_copyA_in_type2. In the 174 reports: ml, vert_type1_lopho, oldHGT_gastropod, hostHGT_type1_gastropod, hostHGT_type2_gastropod.
Those reports use short labels (t0, t1, ...); `results/egln196_tip_names.csv` gives the names. `scripts/run_egln196_modal.py` is a cleaned copy of what ran on Modal.
