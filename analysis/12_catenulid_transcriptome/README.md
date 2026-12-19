# 12 — HIF pathway in a catenulid
No assembled catenulid genome was public in December 2026, so the reference transcriptome of *Stenostomum brevipharyngium* was searched
(Gąsiorowski et al. 2023, https://doi.org/10.5281/zenodo.8239273, CC-BY 4.0; 35,979 transcripts).

**Result:** HIFα, EGLN and VHL not detected. ARNT, SIM, AHR, ADO and elongins B and C present (`results/Sbre_HIF_pathway_calls.csv`).
The same calls came from the transcripts and from 25,734 TransDecoder proteins. 823 of 954 BUSCO metazoa_odb10 genes passed their score cut-off.

**Limit:** a transcriptome holds only expressed genes, so this supports the absences but does not prove them. This species is not in the 108-species set or the loss counts.

`results/Sbre_pathway_transcripts.fna` holds the transcripts of the genes that were found. `search_catenulid_transcriptome.sh` lists the commands.
