"""Fig. S5 - VHL hydroxyproline-binding pocket. Data: S5_vhl_pocket_panel.aln (MAFFT L-INS-i; X = intron read-through masked), S5_groups.csv, S5_pocket_contacts.csv"""
import os, csv, numpy as np, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle, Circle, Wedge
HERE=os.path.dirname(os.path.abspath(__file__))
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.labelsize":9,"xtick.labelsize":7,"ytick.labelsize":7,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":0.8})
A={}
for l in open(os.path.join(HERE,"S5_vhl_pocket_panel.aln")):
    l=l.strip()
    if l.startswith(">"): k=l[1:]; A[k]=""
    else: A[k]+=l
G=list(csv.DictReader(open(os.path.join(HERE,"S5_groups.csv")))); ct=list(csv.DictReader(open(os.path.join(HERE,"S5_pocket_contacts.csv"))))
COL={"hydroxyl":"#b35410","flank":"#7d3c8c","other":"#1b6f6a"}; BG={"hydroxyl":"#f6dcc6","flank":"#e8d3e3","other":"#e4ecec"}; ROLE={int(r["pos"]):r["role"] for r in ct}
pos={}; k=0
for i,c in enumerate(A["Homo_sapiens"]):
    if c!="-": k+=1; pos[k]=i
cols=[c for c in range(pos[84],pos[120]+1) if sum(A[r["tag"]][c] not in "-X" for r in G)>1]; at={pos[p]:p for p in ROLE}
fig=plt.figure(figsize=(7.2,8.6)); ax=fig.add_axes([0.30,0.245,0.655,0.715]); y=0; names=list(dict.fromkeys(r["group"] for r in G))
for gi,g in enumerate(names):
    y0=y
    for r in [r for r in G if r["group"]==g]:
        ax.text(-1,y," ".join(r["tag"].split("__")[0].split("_"))+("*" if r["lacks_EGLN"] else ""),ha="right",va="center",fontsize=7,style="italic")
        for j,c in enumerate(cols):
            a=A[r["tag"]][c]; p=at.get(c); a="\u00b7" if a=="X" or (a=="-" and r["lacks_first_exon"] and c<pos[94]) else ("\u2013" if a=="-" else a)
            ax.text(j,y,a,ha="center",va="center",fontsize=7,family="DejaVu Sans Mono",color=COL[ROLE[p]] if p else "#333",fontweight="bold" if p else "normal")
        y+=1
    ax.text(len(cols)+0.5,(y0+y-1)/2,g,rotation=90,ha="left",va="center",fontsize=7,color="#444")
    if gi<len(names)-1: ax.axhline(y-0.1,color="#888",lw=0.6)
    y+=0.8
for j,c in enumerate(cols):
    p=at.get(c)
    if p: ax.add_patch(Rectangle((j-0.5,-0.6),1,y-0.2,color=BG[ROLE[p]],lw=0,zorder=0)); ax.text(j,-0.9,str(p),ha="center",va="bottom",rotation=90,fontsize=7,color=COL[ROLE[p]])
ax.set_xlim(-0.7,len(cols)); ax.set_ylim(y-0.5,-2.6); ax.axis("off")
fig.text(0.01,0.975,"a",fontsize=10,fontweight="bold",va="top"); fig.text(0.01,0.222,"b",fontsize=10,fontweight="bold",va="top")
bx=fig.add_axes([0.30,0.02,0.655,0.195]); bx.axis("off"); bx.set_xlim(0,1); bx.set_ylim(7,-0.7)
for i,r in enumerate(ct):
    c=COL[r["role"]]; bx.text(0.02,i,r["aa"]+r["pos"],color=c,fontsize=7,fontweight="bold",va="center",ha="right")
    bx.scatter([0.06],[i],s=26,facecolor=c if r["role"]=="hydroxyl" else "white",edgecolor=c,lw=1)
    bx.text(0.10,i,r["contact"].replace("flanking peptide ","flanking peptide, ").replace("hydroxyl of Hyp564","hydroxyl group of hydroxyproline 564"),color="#333",fontsize=7,va="center")
fig.savefig(os.path.join(HERE,"FigS5_VHL_pocket.png"),dpi=300)
