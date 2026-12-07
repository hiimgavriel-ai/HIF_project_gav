# 09 — Check of collaborator thesis claims (NPAS, CLOCK, PER)

Claims checked: NPAS(1,3) in *Schmidtea mediterranea* and *Clonorchis sinensis*; CLOCK in
*Macrostomum*; PER in *Macrostomum* and *Anoplocephala*; NPAS4 in *Macrostomum*. Evidence: Pfam domain
scans (iE<0.001), BLASTP vs 20,429 reviewed human proteins (best family + runner-up ratio), focused ML
trees, genome tBLASTn. The collaborator's own tree/FASTA files are not redistributed here.

| Claim | Verdict |
|---|---|
| NPAS1/3 in *Schmidtea* (SMEST047742001.1) | correct — bHLH+PAS-A+PAS-B; NPAS1/3+trh clade 97.9/97; own locus CM174978.1 ~36.17 Mb |
| NPAS1/3 in *Clonorchis* | not supported — only SIM/AHR/ARNT in the tree input; KAG5443036.1 = SIM |
| CLOCK in *M. lignano* (PAA52949.1) | correct — CLOCK/NPAS2 clade 96.9/98; also reported by Stanton et al. 2026 (Photochem Photobiol, doi:10.1111/php.70100) |
| PER in *Macrostomum* (PAA54556.1/PAA84041.1) | incorrect — bZIP (CREB-like), no PAS; not reported by Stanton et al. 2026 |
| PER in *Anoplocephala* (KAM75331xx/KAM75335xx) | incorrect — bHLH-only fragments, no PAS |
| NPAS4 in *Macrostomum* (PAA75882.1) | plausible — NPAS4 clade 98.7/100 |

Files: `James_thesis_claims_check.csv` (summary), `NPAS_candidate_check_Clonorchis_Schmidtea_v2.csv`
(25 sequences), `macro_anoplo_check.csv`, `Smed_NPAS_SIM_tblastn_GCA_057920485.1.tsv`,
`NPAS_SIM_check_ML.treefile` + alignment, `CLOCK_check_ML.treefile` + alignment.
