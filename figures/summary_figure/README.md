# Summary figure - Independent collapse of the HIF oxygen-sensing pathway in flatworms

Placed **before Figure 1**. Two panels, read as a zoom:

- **A - across animals (Spiralia).** HIFa/EGLN/VHL/ADO in five lophotrochozoans
  (all retained), Platyhelminthes (HIFa absent; EGLN/VHL mosaic; ADO present),
  and two rotifers. The pathway is conserved across Lophotrochozoa and
  independently lost in rotifers and flatworms.
- **B - within Platyhelminthes.** Clade cladogram with Trematoda expanded to
  families. HIFa is lost at the phylum stem (all 109 spp). EGLN and VHL are
  retained only in Trematoda and then lost **independently** (loss 1 = Diplostomida
  stem; loss 2 = Microphallidae; loss 3 = Gorgoderidae). Orange family labels
  (Aporocotylidae, Diplostomidae, Gorgoderidae) are EGLN-lost / VHL-kept cases;
  gray dots (Clinostomidae, Microphallidae VHL) are weak-assembly absences from
  `Q1_absence_audit_trematoda.csv`.

## Data provenance
- Panel B dot states + loss events: this study (bhlhpas presence/absence survey,
  `Q1_absence_audit_trematoda.csv`, `Q8_ancestral_state_reconstruction.csv`).
- Panel A **non-flatworm taxa** (Mytilus, Octopus, Lingula, Brachionus, Adineta)
  are from prior Spiralia data, **not** this session's pipeline - cite the
  original source. The molluscan and annelid signal was independently confirmed
  here (HIFa 4/4 in mollusc controls; Capitella / Helobdella anchors).
- Both cladogram topologies are schematic (standard, citable arrangements), not
  computed trees. State this in the caption.

## Files
- `summary_figure.py` - standalone renderer (matplotlib + numpy only); all tree
  topologies and dot states are embedded in the script.

## Reproduce
```bash
python summary_figure.py      # writes Summary_figure.png / .svg
```
