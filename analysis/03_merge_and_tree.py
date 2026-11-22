"""STEP 3 - merge 109x8 matrix + bHLH-PAS family tree + clade-membership validation.
Merge proteome+genome calls. Collect confident/ambiguous proteins + 27 refs ->
MAFFT --auto -> trimAl -gappyout -> IQ-TREE (LG+G4, -B 1000) -> midpoint root.
Family confirmed iff query falls within that family's monophyletic reference clade
(dendropy MRCA). HIFalpha-scored loci place with NPAS -> HIFalpha called absent."""
import subprocess, dendropy
subprocess.run("mafft --auto --thread 8 tree/bhlhpas_tree_input.faa > tree/aln.faa",shell=True)
subprocess.run("trimal -in tree/aln.faa -out tree/trim.faa -gappyout",shell=True)
subprocess.run("iqtree -s tree/trim.faa -m LG+G4 -B 1000 -T 8 -pre tree/bhlhpas",shell=True)
t=dendropy.Tree.get(path="tree/bhlhpas.treefile",schema="newick"); t.reroot_at_midpoint()
# for each family: MRCA of its reference leaves; query is confident iff inside that clade (ref-pure).
