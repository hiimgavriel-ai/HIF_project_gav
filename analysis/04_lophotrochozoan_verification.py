"""STEP 4 - paralog verification with lophotrochozoan anchors (CLOCK/BMAL/NPAS tentatives).
Add named mollusc orthologs (Biomphalaria/Crassostrea/Gigantopelta: CLOCK/ARNT/HIFa/SIM/AHR/NPAS)
+ homology-derived annelid BMAL/CYCLE & PER (Capitella/Helobdella). Re-tree 48 tentatives +
enriched refs + confirmed-ARNT reps: MAFFT->trimAl->IQ-TREE (ModelFinder MFP -> Q.INSECT+G4, -B 1000).
Result: anchored CLOCK clade excludes all flatworm 'CLOCK' -> CLOCK absent; BMAL/NPAS fall outside
the clean ARNT clade, nearest BMAL/NPAS but refs polyphyletic -> divergent paralog, orthology unresolved."""
import subprocess
subprocess.run("mafft --auto --thread 8 lopho/focused_tree_input.faa > lopho/aln.faa",shell=True)
subprocess.run("trimal -in lopho/aln.faa -out lopho/trim.faa -gappyout",shell=True)
subprocess.run("iqtree -s lopho/trim.faa -m MFP -B 1000 -T 8 -pre lopho/focused",shell=True)
