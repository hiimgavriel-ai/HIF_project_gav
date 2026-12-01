#!/usr/bin/env python3
"""
Figure 2 panel c - gene architecture of EGLN and VHL in Clonorchis sinensis.
EGLN is intronless (1 exon); VHL is multi-exon (3 exons).

Exon coordinates in csin_exon_coords.csv were obtained by projecting the
C. sinensis EGLN (UniProt H2KRL3) and VHL (UniProt G7YT08) proteins onto the
genome GCA_003604175.2 (CSKR.v2) with:
    miniprot --gff GCA_003604175.2_CSKR.v2_genomic.fna queries.faa
(identity >= 99.8%). Output: FigS_exon_structure.png / .svg
"""
import os, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
HERE=os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none"})
EGLN_C="#e07b20"; VHL_C="#1b8a7a"
df=pd.read_csv(os.path.join(HERE,"csin_exon_coords.csv"))
def exons(g):
    s=df[df.gene==g].sort_values("start"); o=s.start.min()
    return [(r.start-o, r.end-o) for _,r in s.iterrows()]
egln=exons("EGLN"); vhl=exons("VHL")
fig,ax=plt.subplots(figsize=(9.6,2.8))
def draw(y,ex,color,h=0.34):
    ax.plot([min(s for s,_ in ex)/1000,max(e for _,e in ex)/1000],[y,y],color="#555",lw=1.3,zorder=1)
    for s,e in ex: ax.add_patch(Rectangle((s/1000,y-h/2),(e-s)/1000,h,facecolor=color,edgecolor="k",lw=0.6,zorder=3))
draw(1.0,egln,EGLN_C); draw(0.0,vhl,VHL_C)
ax.text(-0.35,1.0,"EGLN",ha="right",va="center",fontsize=12,fontweight="bold",color=EGLN_C)
ax.text(-0.35,0.0,"VHL",ha="right",va="center",fontsize=12,fontweight="bold",color=VHL_C)
ax.text(max(e for _,e in egln)/1000+0.15,1.0,"single coding exon, ~1.27 kb",va="center",fontsize=8.5,color="#333")
ax.text(max(e for _,e in vhl)/1000+0.15,0.0,"multi-exon, 9.6 kb",va="center",fontsize=8.5,color="#333")
ax.plot([0,1],[-0.75,-0.75],color="k",lw=1.6); ax.text(0.5,-0.98,"1 kb",ha="center",fontsize=8)
ax.set_xlim(-2.6,13.2); ax.set_ylim(-1.25,1.75); ax.axis("off")
ax.set_title("Gene architecture in $\\it{Clonorchis}$ $\\it{sinensis}$: EGLN is a single-exon gene, VHL is multi-exon",
             loc="left",fontsize=10.5,fontweight="normal",x=0.04)
fig.text(0.012,0.965,"c",fontsize=15,fontweight="bold",va="top")
fig.text(0.04,0.03,"miniprot projection of C. sinensis EGLN (UniProt H2KRL3) and VHL (G7YT08) onto GCA_003604175.2 "
         "(identity 99.8%). Single-exon EGLN is consistent with retrotransposition or intron loss of a vertically inherited gene "
         "(host transfer already rejected).",fontsize=6.3,color="#666")
for ext in ("png","svg"): fig.savefig(os.path.join(HERE,f"FigS_exon_structure.{ext}"),dpi=220,bbox_inches="tight",facecolor="white")
if __name__=="__main__": pass
