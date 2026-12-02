#!/usr/bin/env python3
"""Figure 4 - VHL and EGLN expression in Fasciola hepatica.
a  UMAPs (author cell-type annotation; EGLN-detected cells; VHL-detected cells)
b  cell-type transcript enrichment (per-library open circles; geometric mean diamonds; filled = FDR < 0.1)
c  odds that an EGLN-positive unit is also VHL-positive at Visium-spot and single-cell resolution
Inputs: Q27_umap_cells.csv, Q15_celltype_enrichment.csv, Q15_per_library_OE.csv, Q15_coexpression_by_resolution.csv
Output: Figure4.{pdf,svg,png}; 180 mm wide; fonts 8/7/6 pt."""
import os, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from matplotlib.lines import Line2D
HERE=os.path.dirname(os.path.abspath(__file__)); load=lambda n: pd.read_csv(os.path.join(HERE,n))
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"svg.fonttype":"none","pdf.fonttype":42,
                     "axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,"xtick.labelsize":6,"ytick.labelsize":6})
L,M,S=8,7,6
EGLN_C,VHL_C,GREY="#e3820e","#1b8a7a","#d9d9d9"
cells=load("Q27_umap_cells.csv"); enr=load("Q15_celltype_enrichment.csv"); oe=load("Q15_per_library_OE.csv"); cox=load("Q15_coexpression_by_resolution.csv")
N=len(cells); ne=int((cells.EGLN>0).sum()); nv=int((cells.VHL>0).sum())
order=enr[enr.gene=="EGLN"].sort_values("OE_gm",ascending=False).cell_type.tolist()
ctypes=list(cells.cell_type.value_counts().index)
pal=plt.cm.tab20(np.linspace(0,1,20)); cmap={ct:pal[i] for i,ct in enumerate(ctypes)}
NUDGE={"early vitellocytes":(1.2,0.6),"stem cells":(-0.6,0.0),"early female germ cells":(0.6,-0.3),"late female germ cells":(-0.3,0.35),"elf5+":(-0.8,0)}
def ub(ax):
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]

fig=plt.figure(figsize=(180/25.4,150/25.4))
W=0.995-0.01; uw=W/3-0.01
axs=[fig.add_axes([0.01+i*(uw+0.015),0.56,uw,0.40]) for i in range(3)]
ax=axs[0]; ub(ax)
for ct in ctypes:
    m=cells.cell_type==ct; ax.scatter(cells.UMAP1[m],cells.UMAP2[m],s=0.6,c=[cmap[ct]],linewidths=0,rasterized=True)
for ct in ctypes:
    m=cells.cell_type==ct
    dx,dy=NUDGE.get(ct,(0,0))
    ax.text(cells.UMAP1[m].median()+dx,cells.UMAP2[m].median()+dy,ct,fontsize=4.6,ha="center",va="center",
            bbox=dict(boxstyle="round,pad=0.08",fc="white",ec="none",alpha=0.6))
ax.set_title(f"{len(ctypes)} annotated cell types, {N:,} cells",fontsize=M,pad=3)
for ax,g,col,n in [(axs[1],"EGLN",EGLN_C,ne),(axs[2],"VHL",VHL_C,nv)]:
    ub(ax); m=cells[g]>0
    ax.scatter(cells.UMAP1[~m],cells.UMAP2[~m],s=0.5,c=GREY,linewidths=0,rasterized=True)
    ax.scatter(cells.UMAP1[m],cells.UMAP2[m],s=1.4,c=col,linewidths=0,rasterized=True)
    ax.set_title(f"{g} detected in {n:,} cells ({100*n/N:.1f}%)",fontsize=M,color=col,pad=3)
ylim=axs[0].get_ylim(); xlim=axs[0].get_xlim()
for a in axs[1:]: a.set_xlim(xlim); a.set_ylim(ylim)

# b enrichment
axb=fig.add_axes([0.175,0.085,0.47,0.40])
ypos={ct:(len(order)-1-i) for i,ct in enumerate(order)}; FLOOR=0.01; clip=lambda v: float(np.clip(v,FLOOR,60))
for g,col,off in [("EGLN",EGLN_C,0.17),("VHL",VHL_C,-0.17)]:
    sub=oe[oe.gene==g]
    for ct in order:
        s=sub[sub.cell_type==ct]
        if len(s)==0: continue
        jit=(np.random.RandomState(42).rand(len(s))-0.5)*0.12
        axb.scatter([clip(v) for v in s.OE],ypos[ct]+off+jit,s=6,facecolors="none",edgecolors=col,linewidths=0.5,zorder=2)
    e=enr[enr.gene==g].set_index("cell_type")
    for ct in order:
        if ct not in e.index: continue
        r=e.loc[ct]; f=r.q_BH<0.1
        axb.scatter(clip(r.OE_gm),ypos[ct]+off,marker="D",s=20,facecolors=(col if f else "white"),edgecolors=col,linewidths=0.8,zorder=4)
axb.axvline(1,ls="--",color="#555",lw=0.6)
axb.set_xscale("log"); axb.set_xlim(FLOOR*0.8,70); axb.set_xticks([0.01,0.1,1,10]); axb.set_xticklabels(["<0.01","0.1","1","10"])
axb.xaxis.set_minor_formatter(NullFormatter())
axb.set_yticks(range(len(order))); axb.set_yticklabels(list(reversed(order)),fontsize=S); axb.set_ylim(-0.6,len(order)-0.4)
axb.set_xlabel("observed / expected transcripts (cell-type depth)",fontsize=S)
for s in ["top","right"]: axb.spines[s].set_visible(False)
axb.legend(handles=[Line2D([0],[0],marker="D",color="none",markerfacecolor=c,markeredgecolor=c,markersize=4,label=f"{g}, FDR < 0.1") for g,c in [("EGLN",EGLN_C),("VHL",VHL_C)]]+
                   [Line2D([0],[0],marker="D",color="none",markerfacecolor="white",markeredgecolor="#555",markersize=4,label="FDR ≥ 0.1"),
                    Line2D([0],[0],marker="o",color="none",markerfacecolor="white",markeredgecolor="#555",markersize=3,label="single library")],
           loc="lower right",frameon=False,fontsize=S,handletextpad=0.3,labelspacing=0.3)

# c forest
axc=fig.add_axes([0.83,0.30,0.155,0.17])
rows=list(cox.itertuples(index=False)); lab=[]
for i,r in enumerate(rows):
    y=len(rows)-1-i; axc.plot([r.lo,r.hi],[y,y],color="#333",lw=0.9); axc.scatter(r.OR,y,s=14,color="#222",zorder=3)
    adj="depth" if r.adjust=="depth" else "depth, cell type, library"
    lab.append(f"{r.level}, n = {int(r.n):,}\nadjusted for {adj}")
axc.axvline(1,ls="--",color="#555",lw=0.6); axc.set_xscale("log"); axc.set_xlim(0.5,4)
axc.set_xticks([0.5,1,2,4]); axc.set_xticklabels(["0.5","1","2","4"]); axc.xaxis.set_minor_formatter(NullFormatter())
axc.set_yticks(range(len(rows))); axc.set_yticklabels(list(reversed(lab)),fontsize=S); axc.set_ylim(-0.6,len(rows)-0.4)
axc.set_xlabel("odds ratio, EGLN+ unit\nalso VHL+ (95% CI)",fontsize=S)
for s in ["top","right"]: axc.spines[s].set_visible(False)
for x,y,l in [(0.005,0.985,"a"),(0.005,0.50,"b"),(0.60,0.50,"c")]:
    fig.text(x,y,l,fontsize=L+2,fontweight="bold",va="top")
for ext in ("pdf","svg","png"): fig.savefig(os.path.join(HERE,f"Figure4.{ext}"),dpi=600 if ext=="png" else 600,facecolor="white")
print(N,ne,nv); print(cox.to_string())
