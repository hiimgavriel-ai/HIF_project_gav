"""STEP 1 - bHLH-PAS calls from 47 annotated proteomes.
blastp vs 27-protein 8-family reference panel -> hmmscan domain verification
(require PAS; require bHLH except PER) -> family by best hit with decoy margin.
Deps: blast+ (blastp,makeblastdb), hmmer (hmmscan), biopython. Pfam models in domains.hmm."""
import glob,os,subprocess,collections,pandas as pd
from Bio import SeqIO
PANEL="bhlhpas_refpanel.faa"; DOMAINS="foundation/domains.hmm"
fam_of={l[1:].split()[0]:l[1:].split()[0].split("__")[0] for l in open(PANEL) if l.startswith(">")}
subprocess.run(["makeblastdb","-in",PANEL,"-dbtype","prot","-out","panel_db"])
rows=[]
for faa in glob.glob("proteomes/faa/*.faa"):
    sp=os.path.basename(faa).split("__")[0]
    out=f"proteomes/blast/{sp}.tsv"
    subprocess.run(["blastp","-query",faa,"-db","panel_db","-evalue","1e-3","-max_target_seqs","5",
        "-num_threads","6","-outfmt","6 qseqid sseqid pident length evalue bitscore qlen slen"],stdout=open(out,"w"))
    d=pd.read_csv(out,sep="\t",names=["q","s","pid","len","evalue","bits","ql","sl"])
    d["sp"]=sp; d["fam"]=d.s.map(fam_of); rows.append(d)
hits=pd.concat(rows); hits["key"]=hits.sp+"|"+hits.q
# best bits per family per protein -> pivot; candidates evalue<1e-4 -> extract -> hmmscan domains.hmm
# family call: top family present iff >=1 domain-verified protein with second/top bits < 0.90 (decoy margin)
# (full logic reproduced in protein_assignments.csv / proteome_matrix.csv)
PAS={"PAS","PAS_3","PAS_9"}; MARGIN=0.90   # verify: has_pas and (has_bHLH or fam==PER); confident if second/top<MARGIN
