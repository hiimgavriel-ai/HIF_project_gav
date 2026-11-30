# Supplementary - cross-phyla microsynteny of EGLN and VHL

Addresses the point (Seb Shimeld) that synteny could distinguish retention from HGT.
**Result: there is no conserved cross-phyla microsynteny to break.**

Three phyla that all retain EGLN and VHL (RefSeq annotations):
- *Opisthorchis viverrini* (Trematoda) GCF_000715545.1
- *Lottia gigantea* (Mollusca) GCF_000327385.1
- *Helobdella robusta* (Annelida) GCF_000326865.1

Method: locate EGLN/VHL by blastp, take the +/-5-gene neighbourhood from the GFF,
test orthology of every neighbour by reciprocal-best-hit blastp against the full
proteomes. **Only the focal EGLN (all three) and VHL (mollusc+annelid) are RBH
orthologs across phyla; of 20 flanking genes per locus, 11-15 have orthologs in
another phylum but 0 are syntenic.** Gene order around EGLN/VHL is scrambled in
every lineage, so absence of microsynteny in trematodes is the normal condition at
this depth (~550 Myr) and gives no evidence for HGT. Corroborates the phylogeny
(trematode EGLN nests within Metazoa, closer to annelid *Owenia* than to the snail
host; AU rejects trematode-in-Gastropoda) and the relative-divergence test.

## Files
- `crossphyla_synteny.py` - renderer (regenerates the figure from the tables; no genome needed).
- `neighborhoods.json` - +/-5 neighbourhood (species, locus, offset, protein_id, strand).
- `bh_<A>_<B>.tsv` - best blastp hit of each A-neighbour vs the full B proteome.
- `nb_swissprot.tsv` - best SwissProt match per neighbour (gene labels).

## Reproduce
```bash
python crossphyla_synteny.py
```
