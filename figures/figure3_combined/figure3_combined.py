#!/usr/bin/env python3
"""
Figure 3 (combined) - a: platyhelminth tree with HIFa/EGLN/VHL/ADO presence-absence and
gene-specific loss markers; b: VHL-locus microsynteny; c: EGLN-locus microsynteny.

Layout/labelling only: data come unchanged from
  ../summary_figure/summary_figure.py      (tree topology, per-lineage states, species counts)
  ../figure3_microsynteny/Q28_microsynteny_table.csv   (WormBase ParaSite release 19 loci)
Loss markers (panel a) are placed by Dollo parsimony within Trematoda (no regain).
Diplostomida topology: Q3 species tree + Olson et al. 2003 (see DIPLO).
Outputs: Figure3_combined.{pdf,svg,png}
"""
import os, importlib.util
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch
from matplotlib.lines import Line2D

HERE=os.path.dirname(os.path.abspath(__file__))
FIGS=os.path.dirname(HERE)
spec=importlib.util.spec_from_file_location("sf",os.path.join(FIGS,"summary_figure","summary_figure.py"))
sf=importlib.util.module_from_spec(spec); spec.loader.exec_module(sf)
MS=pd.read_csv(os.path.join(FIGS,"figure3_microsynteny","Q28_microsynteny_table.csv"))
# Diplostomida topology from our 163-gene species tree (Q3; Clinostomidae + Schistosomatidae 98.2/93, Aporocotylidae
# outside) and Olson et al. 2003 (Clinostomidae within Schistosomatoidea; Diplostomidae in Diplostomoidea).
DIPLO=("Diplostomida",[("Diplostomidae",[]),(None,[("Aporocotylidae",[]),("SchistoClino",[("Clinostomidae",[]),("Schistosomatidae",[])])])])
def _swap(n):
    name,kids=n
    if name=="Diplostomida": return DIPLO
    return (name,[_swap(k) for k in kids])
TREE=_swap(sf.treeB)

# ---- house style (matches the other main figures: DejaVu Sans, 8/7/6 pt ladder) ----
BASE,SMALL,TINY=8,7,6
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":BASE,"svg.fonttype":"none","pdf.fonttype":42,
                     "axes.linewidth":0.6,"lines.linewidth":0.8})
TEAL="#1b8a7a"; ORANGE_G="#e3820e"   # gene colours: VHL teal, EGLN orange (as elsewhere in the paper)
RED="#c0392b"; OPEN_EC="#8a8a8a"; GREY="#d2d2d2"; LABEL_OR=sf.ORANGE

# ======================= panel a =======================
def draw_a(ax):
    ax.axis("off"); nB=len(sf.stB)
    leafy,tx,ty,XT=sf.draw_tree(ax,TREE,0.0,3.2,0.0,1.0,lw=0.8)
    name_x=tx(XT)+0.08; col_x0=name_x+2.55; dx=0.48
    RANK={"Cestoda":" (class)","Monogenea":" (class)","Macrostomorpha":" (order)",
          "Polycladida":" (order)","Proseriata/other":" (order)","Tricladida":" (order)"}
    for nm,y in leafy.items():
        ob=nm in ("Aporocotylidae","Diplostomidae","Gorgoderidae")
        ax.text(name_x,ty(y),nm+RANK.get(nm,""),fontsize=SMALL,va="center",color=(LABEL_OR if ob else "black"))
        for j,s in enumerate(sf.stB[nm]):
            if s=="present": ax.plot(col_x0+j*dx,ty(y),"o",ms=5.6,mfc=TEAL,mec="none",zorder=5)
            else:            ax.plot(col_x0+j*dx,ty(y),"o",ms=5.6,mfc="white",mec=OPEN_EC,mew=0.7,zorder=5)
        if nm=="Gorgoderidae": ax.text(col_x0+dx+0.13,ty(y)+0.22,"\u03c8",fontsize=TINY,color="#555",va="center")
        ax.text(col_x0+4*dx+0.15,ty(y),str(sf.spp[nm]),fontsize=TINY,color="#555",va="center",ha="center")
    for j,g in enumerate(sf.GENES): ax.text(col_x0+j*dx,ty(nB-1)+0.95,g,ha="center",fontsize=SMALL)
    ax.text(col_x0+4*dx+0.15,ty(nB-1)+0.95,"spp.",ha="center",fontsize=TINY,color="#777")
    fl=["Macrostomorpha","Polycladida","Proseriata/other","Tricladida"]
    tn=["Schistosomatidae","Aporocotylidae","Clinostomidae","Diplostomidae","Opisthorchiidae","Echinostomatidae",
        "Fasciolidae","Paramphistomidae","Pronocephalidae","Paragonimidae","Microphallidae","Dicrocoeliidae","Gorgoderidae"]
    ax.text(-0.62,ty(np.mean([leafy[n] for n in fl])),"free-living",rotation=90,ha="center",va="center",fontsize=TINY,color="#2e7d32")
    ax.text(-0.62,ty(np.mean([leafy[n] for n in ["Monogenea","Cestoda"]+tn])),"Neodermata (parasitic)",rotation=90,ha="center",va="center",fontsize=TINY,color=LABEL_OR)
    tby=[ty(leafy[n]) for n in tn]; xb=col_x0+4*dx+0.45
    ax.plot([xb,xb,xb-0.06,xb,xb,xb-0.06],[min(tby),max(tby),max(tby),max(tby),min(tby),min(tby)],color=LABEL_OR,lw=0.8)
    ax.text(xb+0.14,np.mean(tby),"Trematoda (class), 13 families",rotation=90,ha="center",va="center",fontsize=TINY,color=LABEL_OR)
    # HIFa loss at the root of the platyhelminth tree
    ry=ty(sf.ROOT_Y["y"]); ax.plot(tx(-0.5),ry,marker="X",ms=8,mfc=RED,mec="white",mew=0.6,zorder=9)
    # EGLN (orange X) and VHL (teal inverted triangle) losses within Trematoda, Dollo parsimony
    EGLN_L=["Diplostomida","Microphallidae","Gorgoderidae"]; VHL_L=["SchistoClino","Microphallidae"]
    def pos(nm,shift=0.0):
        px,x,y=sf.NODES[nm]; mx=(x-0.45) if nm in leafy else (px+x)/2
        return tx(mx)+shift, ty(y)
    for nm in EGLN_L:
        x,y=pos(nm,-0.09 if nm in VHL_L else 0); ax.plot(x,y,marker="X",ms=6.5,mfc=ORANGE_G,mec="white",mew=0.5,zorder=9)
    for nm in VHL_L:
        x,y=pos(nm,0.09 if nm in EGLN_L else 0); ax.plot(x,y,marker="v",ms=6.0,mfc=TEAL,mec="white",mew=0.5,zorder=9)
    ax.set_xlim(-0.8,xb+0.35); ax.set_ylim(-0.8,ty(nB-1)+1.5)
    h=[Line2D([],[],ls="none",marker="o",ms=5.6,mfc=TEAL,mec="none",label="present"),
       Line2D([],[],ls="none",marker="o",ms=5.6,mfc="white",mec=OPEN_EC,mew=0.7,label="absent"),
       Line2D([],[],ls="none",marker="X",ms=7,mfc=RED,mec="white",label="HIF\u03b1 loss (all species)"),
       Line2D([],[],ls="none",marker="X",ms=6.5,mfc=ORANGE_G,mec="white",label="EGLN loss"),
       Line2D([],[],ls="none",marker="v",ms=6,mfc=TEAL,mec="white",label="VHL loss"),
       Line2D([],[],ls="none",marker=r"$\psi$",ms=6,color="#555",mew=0.3,label="EGLN pseudogene fragment"),
       Patch(fc=LABEL_OR,ec="none",label="orange, family retains VHL without EGLN")]
    ax.legend(handles=h,loc="lower left",bbox_to_anchor=(0.0,-0.075),ncol=4,frameon=False,fontsize=TINY,
              handletextpad=0.3,columnspacing=1.0,borderaxespad=0)
    ax.text(0.03,1.0,"HIF\u03b1 is absent from every lineage; EGLN and VHL persist only in Trematoda and were lost independently",
            transform=ax.transAxes,fontsize=BASE,ha="left",va="bottom")

# ======================= panels b, c =======================
SPECIES=[("clonorchis_sinensis","Clonorchis sinensis","WBPS19, PRJDA72781"),
         ("opisthorchis_viverrini","Opisthorchis viverrini","WBPS19, PRJNA222628, opera_v5"),
         ("fasciola_hepatica","Fasciola hepatica","WBPS19, PRJEB58756, FhHiC23"),
         ("schistosoma_mansoni","Schistosoma mansoni","WBPS19, PRJEA36577, SM_V10")]
ANCH={"VHL": {"Smp_050570":"#3b5c9a","Smp_137090":"#6f8f1e","Smp_135560":"#8e2d5a"},
      "EGLN":{"Smp_019760":"#6a51a3","Smp_142770":"#8c6d31","Smp_132940":"#9ecae1"}}
FOCAL={"VHL":TEAL,"EGLN":ORANGE_G}; LOST="schistosoma_mansoni"
NOTE={"VHL":"36.5 kb, no gene; tBLASTn best E = 0.61",
      "EGLN":"no EGLN remnant in 250 kb downstream of Smp_019760; tBLASTn best E = 2.1"}
SUB={"VHL":"VHL is absent in $\\it{Schistosoma}$; its former neighbours are adjacent",
     "EGLN":"EGLN is absent in $\\it{Schistosoma}$; the upstream block is conserved"}

def arrow(ax,x,y,strand,color,w=0.74,h=0.30):
    hl=0.30*w; x0,dx=(x-w/2,w) if strand=="+" else (x+w/2,-w)
    ax.add_patch(FancyArrow(x0,y,dx,0,width=h,head_width=h*1.7,head_length=hl,length_includes_head=True,color=color,lw=0,zorder=3))

def draw_syn(ax,locus):
    sub=MS[MS.locus==locus]; anch=ANCH[locus]
    yof={sp:(len(SPECIES)-1-i) for i,(sp,_,_) in enumerate(SPECIES)}
    for sp,disp,cap in SPECIES:
        row=sub[sub.species==sp].sort_values("start").reset_index(drop=True); y=yof[sp]; n=len(row)
        xs=np.arange(n)-(n-1)/2.0
        ax.plot([xs[0]-0.5,xs[-1]+0.5],[y,y],color="#444",lw=0.7,zorder=1)
        for xi,(_,g) in zip(xs,row.iterrows()):
            smp,off=g.sm_ortholog,g.offset
            if sp!=LOST and off==0:
                col=FOCAL[locus]; ax.text(xi,y+0.36,locus,ha="center",va="bottom",fontsize=TINY,color=FOCAL[locus])
            elif isinstance(smp,str) and smp in anch: col=anch[smp]
            else: col=GREY
            arrow(ax,xi,y,g.strand,col)
        ax.text(-9.6,y+0.13,disp,ha="left",va="center",fontstyle="italic",fontsize=SMALL)
        ax.text(-9.6,y-0.27,cap,ha="left",va="center",fontsize=TINY,color="#777")
        if sp==LOST: ax.text(-9.6,y-0.60,"lacks EGLN and VHL",ha="left",va="center",fontsize=TINY,color=RED)
    ax.text(0,yof[LOST]-0.62,NOTE[locus],ha="center",va="center",fontsize=TINY,color=RED)
    top=len(SPECIES)-1
    ax.text(-9.6,top+1.30,SUB[locus],ha="left",va="bottom",fontsize=BASE)
    hd=[Patch(fc=c,ec="none",label=g) for g,c in anch.items()]+[Patch(fc=GREY,ec="none",label="no detected orthologue")]
    ax.legend(handles=hd,loc="lower right",bbox_to_anchor=(6.4,top+0.78),bbox_transform=ax.transData,ncol=4,frameon=False,fontsize=TINY,
              handlelength=1.0,columnspacing=0.9,handletextpad=0.4,borderaxespad=0)
    ax.set_xlim(-9.7,6.4); ax.set_ylim(-1.05,top+1.70); ax.axis("off")

def main():
    fig=plt.figure(figsize=(180/25.4,8.3))
    axa=fig.add_axes([0.02,0.505,0.96,0.475]); axb=fig.add_axes([0.02,0.245,0.96,0.205]); axc=fig.add_axes([0.02,0.01,0.96,0.205])
    draw_a(axa); draw_syn(axb,"VHL"); draw_syn(axc,"EGLN")
    for ax,l in ((axa,"a"),(axb,"b"),(axc,"c")):
        p=ax.get_position(); fig.text(0.005,p.y1+0.012,l,fontsize=10,fontweight="bold",ha="left",va="top")
    for ext in ("pdf","svg","png"):
        fig.savefig(os.path.join(HERE,f"Figure3_combined.{ext}"),dpi=300,bbox_inches="tight",facecolor="white")
    # bbox overlap check (text + legends)
    r=fig.canvas.get_renderer(); import matplotlib as mpl
    items=[(t.get_text()[:30],t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
    leg=[("LEGEND%d"%i,l.get_window_extent(r)) for i,l in enumerate(fig.findobj(mpl.legend.Legend))]
    ov=[(a,b) for i,(a,ba) in enumerate(items) for b,bb in items[i+1:] if ba.overlaps(bb)]
    legtxt={id(t) for l in fig.findobj(mpl.legend.Legend) for t in l.get_texts()}
    ov+=[(n,t.get_text()[:30]) for n,lb in leg for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and id(t) not in legtxt and t.get_window_extent(r).overlaps(lb)]
    print("overlaps:",ov)
    return fig

if __name__=="__main__":
    main()
