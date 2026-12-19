# 13 - EGLN zinc finger and VHL beta-domain

Question: do flatworm EGLN proteins have the MYND-type zinc finger (PF01753, IPR002893), and do the VHL proteins have the VHL beta-domain (PF01847)?

- All 28 flatworm VHL proteins have the beta-domain.
- All 14 trematode EGLN proteins lack the zinc finger. They keep the catalytic domain and the Fe / 2-oxoglutarate residues (H313, D315, H374, R383 in human EGLN1).
- Proseriate EGLN copy B has the finger in all seven species. The N-terminus of copy A was not recovered, so it cannot be scored.
- No finger was found 8-60 kb upstream of EGLN in ten trematode species. The same search found it at all four proseriate copy B loci tested.
- For comparison, 37 of 39 EGLN proteins from other lophotrochozoans have the finger; human EGLN2 and EGLN3 do not.

Method: Pfam annotations from InterPro for UniProt entries; hmmsearch for genome-derived sequences with the two profiles here, built from non-flatworm proteins. Per-species results are in `EGLN_VHL_domain_check.csv`.
