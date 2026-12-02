#!/usr/bin/env python3
"""Fig. S5 - VHL hydroxyproline-binding pocket conservation.
a  alignment of VHL residues 84-120 (human numbering) in HIFa-bearing invertebrates and trematodes (HIFa absent)
b  what each pocket residue contacts in the HIF-1a degron (PDB 1LM8; distances from Q17/Q18 analysis)
Inputs: S5_vhl_pocket_panel.aln (Q17 MAFFT alignment), S5_pocket_contacts.csv."""
import os, collections, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import AlignIO
HERE=os.path.dirname(os.path.abspath(__file__))
mpl.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","pdf.fonttype":42})
aln=AlignIO.read(os.path.join(HERE,"S5_vhl_pocket_panel.aln"),"fasta"); S={r.id:str(r.seq) for r in aln}; ids=[r.id for r in aln]
hum=S["Homo_sapiens"]; pos={}; k=0
for i,c in enumerate(hum):
    if c!="-": k+=1; pos[i]=k
c0=[i for i,p in pos.items() if p==84][0]; c1=[i for i,p in pos.items() if p==120][0]; cols=list(range(c0,c1+1))
TREM=("Opisthorchis","Clonorchis","Fasciola","Paragonimus","Calicophoron","Phyllodistomum")
grpA=[i for i in ids if not i.startswith(TREM)]; grpB=[i for i in ids if i.startswith(TREM)]
ct=pd.read_csv(os.path.join(HERE,"S5_pocket_contacts.csv")); ROLE=dict(zip(ct.pos,ct.role))
COL={"hydroxyl":"#d2691e","flank":"#8e3b7a","other":"#1b6f6a"}; BG={"hydroxyl":"#f6dcc6","flank":"#e8d3e3","other":"#e6e6e6"}
def cons(g): return "".join(collections.Counter(S[t][c] for t in g).most_common(1)[0][0] for c in cols)
def nm(i):
    p=i.split("_"); 
    return " ".join(p[:2])+(" "+" ".join(p[2:]) if len(p)>2 else "")
rows=[(nm(i),[S[i][c] for c in cols],False) for i in grpA]+[("consensus, HIFα present",list(cons(grpA)),True)]
rows+=[(nm(i),[S[i][c] for c in cols],False) for i in grpB]+[("consensus, trematodes",list(cons(grpB)),True)]
fig=plt.figure(figsize=(180/25.4,165/25.4)); ax=fig.add_axes([0.33,0.31,0.62,0.63])
n=len(rows); dx=1.0
for j,c in enumerate(cols):
    p=pos.get(c)
    if p in ROLE:
        ax.add_patch(Rectangle((j-0.5,-0.5),1,n,color=BG[ROLE[p]],lw=0,zorder=0))
        ax.text(j,-0.9,str(p),ha="center",va="bottom",fontsize=6,rotation=90,color=COL[ROLE[p]])
for r,(name,seq,isc) in enumerate(rows):
    ax.text(-1.0,r,name,ha="right",va="center",fontsize=6.5 if not isc else 6.8,style="normal" if isc else "italic",fontweight="bold" if isc else "normal")
    for j,a in enumerate(seq):
        p=pos.get(cols[j]); col=COL[ROLE[p]] if p in ROLE else "#333"
        ax.text(j,r,a,ha="center",va="center",fontsize=6.5,family="DejaVu Sans Mono",color=col,fontweight="bold" if (isc or p in ROLE) else "normal")
sep=len(grpA)+0.5; ax.axhline(sep,color="#555",lw=0.6)
ax.text(len(cols)+0.2,len(grpA)/2,"HIFα present",rotation=90,va="center",fontsize=6.5,color="#555")
ax.text(len(cols)+0.2,sep+len(grpB)/2+0.5,"HIFα absent (trematodes)",rotation=90,va="center",fontsize=6.5,color="#555")
ax.set_xlim(-0.6,len(cols)+0.8); ax.set_ylim(n-0.4,-2.2); ax.axis("off")
fig.text(0.005,0.985,"a",fontsize=10,fontweight="bold",va="top"); fig.text(0.04,0.985,"Hydroxyl-binding residues are invariant; only position 110 changes in kind",fontsize=8,va="top")
bx=fig.add_axes([0.33,0.02,0.62,0.19]); bx.axis("off")
fig.text(0.005,0.255,"b",fontsize=10,fontweight="bold",va="top"); fig.text(0.04,0.255,"Contacts of each pocket residue with the HIF-1α degron (PDB 1LM8)",fontsize=8,va="top")
for i,r in ct.iterrows():
    y=0.94-i*0.145; c=COL[r.role]
    bx.text(0.0,y,f"{r.aa}{r.pos}",color=c,fontsize=7,fontweight="bold",va="center",ha="right",transform=bx.transAxes)
    bx.scatter([0.06],[y],s=30,transform=bx.transAxes,facecolor=c if r.role=="hydroxyl" else "white",edgecolor=c,lw=1.0)
    bx.text(0.12,y,r.contact,color=c,fontsize=6.5,va="center",transform=bx.transAxes)
fig.text(0.33,0.292,"orange, hydrogen bonds to the Hyp564 hydroxyl (Ser111, His115); purple, reads flanking residues (110);\nteal, other pocket contacts",fontsize=6,color="#555",va="top")
for ext in ("pdf","svg","png"): fig.savefig(os.path.join(HERE,f"FigS5_VHL_pocket.{ext}"),dpi=300,facecolor="white")
