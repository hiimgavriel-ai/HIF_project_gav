#!/usr/bin/env python3
"""
Summary figure - Independent collapse of the HIF oxygen-sensing pathway in flatworms.

Panel A : platyhelminth clade cladogram with Trematoda expanded to families -
          HIFa lost phylum-wide at the stem; EGLN/VHL retained only in Trematoda,
          then lost independently of each other (Dollo; gene-labelled loss markers).
Panel B : HIFa/EGLN/VHL/ADO across protostomes (Lophotrochozoa + rotifers +
          Platyhelminthes + Crustacea) - the pathway is conserved but
          independently lost in rotifers, flatworms, and some crustaceans.

Crustacean HIF-module states (Daphnia retained; copepod + barnacle lost) are from
Graham & Barreto 2020, Mol Biol Evol 37:1342-1349 (doi:10.1093/molbev/msaa008).
ADO was not assessed there, so it is marked "not assessed" for crustaceans.
Dot states and loss events for the platyhelminth panel are from this study.
Both cladogram topologies are schematic (standard, citable arrangements).

Output: Summary_figure.{png,svg}
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.markers import MarkerStyle
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
TEAL="#1b8a7a"; OPEN_EC="#8a8a8a"; GRAY="#c6c6c6"; RED="#c0392b"; ORANGE="#e07b20"; NA_EC="#bcbcbc"
GENES=["HIF\u03b1","EGLN","VHL","ADO"]
BB=dict(facecolor="white", edgecolor="none", pad=0.8)

def maxdepth(node,d=0):
    name,kids=node
    return d if not kids else max(maxdepth(k,d+1) for k in kids)

NODES={}   # name -> (parent_x, node_x, y) for every named node (leaf or internal)
ROOT_Y={}
def layout(node, X_TIP):
    segs=[]; leafy={}; counter=[0]; NODES.clear()
    def rec(nd, depth):
        name,kids=nd
        if not kids:
            y=counter[0]; counter[0]+=1; leafy[name]=y; return y
        ys=[rec(k,depth+1) for k in kids]; y=sum(ys)/len(ys)
        segs.append((depth,min(ys),depth,max(ys)))
        for k,cy in zip(kids,ys):
            cx = X_TIP if not k[1] else depth+1
            segs.append((depth,cy,cx,cy))
            if k[0]: NODES[k[0]]=(depth,cx,cy)
        return y
    ROOT_Y["y"]=rec(node,0); return segs, leafy

def leafy_mean(leafy): return sum(leafy.values())/len(leafy)

def draw_tree(ax, node, x0, xspan, y0, yscale, lw=1.3):
    md=maxdepth(node); X_TIP=md+0.6
    segs,leafy=layout(node, X_TIP)
    def tx(x): return x0 + (x/X_TIP)*xspan
    def ty(y): return y0 + y*yscale
    m=ROOT_Y["y"]
    ax.plot([tx(-0.5),tx(0)],[ty(m),ty(m)],color="k",lw=lw)
    for (a,b,c,d) in segs:
        ax.plot([tx(a),tx(c)],[ty(b),ty(d)],color="k",lw=lw,solid_capstyle="round",zorder=1)
    return leafy, tx, ty, X_TIP

def dot(ax,x,y,state,ms):
    if state=="present":   ax.plot(x,y,marker="o",ms=ms,mfc=TEAL,mec="none",ls="none",zorder=5)
    elif state=="absent":  ax.plot(x,y,marker="o",ms=ms,mfc="white",mec=OPEN_EC,mew=1.1,ls="none",zorder=5)
    elif state=="gray":    ax.plot(x,y,marker="o",ms=ms,mfc=GRAY,mec=OPEN_EC,mew=0.8,ls="none",zorder=5)
    elif state=="na":      ax.plot(x,y,marker="s",ms=ms-3,mfc="none",mec=NA_EC,mew=1.0,ls="none",zorder=5)
    elif state=="mosaic":
        ax.plot(x,y,marker=MarkerStyle("o",fillstyle="left"), ms=ms,mfc=TEAL, mec=OPEN_EC,mew=0.8,ls="none",zorder=5)
        ax.plot(x,y,marker=MarkerStyle("o",fillstyle="right"),ms=ms,mfc="white",mec=OPEN_EC,mew=0.8,ls="none",zorder=5)

def xmark(ax,x,y,ms=13):
    ax.plot(x,y,marker="X",ms=ms,mfc=RED,mec="white",mew=0.8,ls="none",zorder=9)

def leaf(n): return (n,[])

# ------------- data -------------
treeA = (None,
 [(None,
   [(None,
     [(None,
       [('Lottia gigantea', []),
        (None, [('Octopus sinensis', []), ('Mytilus galloprovincialis', [])])]),
      (None, [('Capitella teleta', []), ('Lingula anatina', [])])]),
    ('Platyhelminthes', []),
    (None, [('Brachionus plicatilis', []), ('Adineta ricciae', [])])]),
  (None,
   [('Daphnia pulex', []),
    (None, [('Tigriopus californicus', []), ('Amphibalanus amphitrite', [])])])])

stateA = {'Adineta ricciae': ['absent', 'absent', 'absent', 'present'],
 'Amphibalanus amphitrite': ['absent', 'absent', 'absent', 'na'],
 'Brachionus plicatilis': ['absent', 'absent', 'absent', 'absent'],
 'Capitella teleta': ['present', 'present', 'present', 'present'],
 'Daphnia pulex': ['present', 'present', 'present', 'na'],
 'Lingula anatina': ['present', 'present', 'present', 'present'],
 'Lottia gigantea': ['present', 'present', 'present', 'present'],
 'Mytilus galloprovincialis': ['present', 'present', 'present', 'present'],
 'Octopus sinensis': ['present', 'present', 'present', 'present'],
 'Platyhelminthes': ['absent', 'mosaic', 'mosaic', 'present'],
 'Tigriopus californicus': ['absent', 'absent', 'absent', 'na']}

treeB = (None,
 [('Macrostomorpha', []),
  (None,
   [('Polycladida', []),
    (None,
     [('Proseriata/other', []),
      (None,
       [('Tricladida', []),
        (None,
         [('Trematoda',
           [('Diplostomida',
             [('Schistosomatidae', []),
              (None,
               [('Aporocotylidae', []), (None, [('Clinostomidae', []), ('Diplostomidae', [])])])]),
            (None,
             [('Opisthorchiidae', []),
              (None,
               [(None,
                 [('Echinostomatidae', []),
                  (None,
                   [('Fasciolidae', []),
                    (None, [('Paramphistomidae', []), ('Pronocephalidae', [])])])]),
                (None,
                 [('Paragonimidae', []),
                  (None,
                   [('Microphallidae', []),
                    (None, [('Dicrocoeliidae', []), ('Gorgoderidae', [])])])])])])]),
          ('MonoCest', [('Monogenea', []), ('Cestoda', [])])])])])])])

stB = {'Aporocotylidae': ['absent', 'absent', 'present', 'present'],
 'Cestoda': ['absent', 'absent', 'absent', 'present'],
 'Clinostomidae': ['absent', 'absent', 'absent', 'present'],
 'Dicrocoeliidae': ['absent', 'present', 'present', 'present'],
 'Diplostomidae': ['absent', 'absent', 'present', 'present'],
 'Echinostomatidae': ['absent', 'present', 'present', 'present'],
 'Fasciolidae': ['absent', 'present', 'present', 'present'],
 'Gorgoderidae': ['absent', 'absent', 'present', 'present'],
 'Macrostomorpha': ['absent', 'absent', 'absent', 'present'],
 'Microphallidae': ['absent', 'absent', 'absent', 'present'],
 'Monogenea': ['absent', 'absent', 'absent', 'present'],
 'Opisthorchiidae': ['absent', 'present', 'present', 'present'],
 'Paragonimidae': ['absent', 'present', 'present', 'present'],
 'Paramphistomidae': ['absent', 'present', 'present', 'present'],
 'Polycladida': ['absent', 'absent', 'absent', 'present'],
 'Pronocephalidae': ['absent', 'present', 'present', 'present'],
 'Proseriata/other': ['absent', 'absent', 'absent', 'present'],
 'Schistosomatidae': ['absent', 'absent', 'absent', 'present'],
 'Tricladida': ['absent', 'absent', 'absent', 'present']}

spp = {'Aporocotylidae': 1,
 'Cestoda': 36,
 'Clinostomidae': 1,
 'Dicrocoeliidae': 1,
 'Diplostomidae': 2,
 'Echinostomatidae': 1,
 'Fasciolidae': 3,
 'Gorgoderidae': 1,
 'Macrostomorpha': 4,
 'Microphallidae': 1,
 'Monogenea': 8,
 'Opisthorchiidae': 3,
 'Paragonimidae': 4,
 'Paramphistomidae': 1,
 'Polycladida': 3,
 'Pronocephalidae': 1,
 'Proseriata/other': 8,
 'Schistosomatidae': 16,
 'Tricladida': 12}


# ------------- render -------------
def draw_platy(ax):
    ax.axis("off"); nB=len(stB)
    leafyB,txB,tyB,XTB=draw_tree(ax,treeB,0.0,4.6,0.0,1.0,lw=1.25)
    name_x=txB(XTB)+0.12; col_x0=name_x+3.6; dx=0.70
    RANK={"Cestoda":" (class)","Monogenea":" (class)","Macrostomorpha":" (order)",
          "Polycladida":" (order)","Proseriata/other":" (order)","Tricladida":" (order)"}
    for nm,y in leafyB.items():
        ob = nm in ("Aporocotylidae","Diplostomidae","Gorgoderidae")
        ax.text(name_x,tyB(y),nm+RANK.get(nm,""),fontsize=8.3,va="center",
                color=(ORANGE if ob else "black"),fontweight=("bold" if ob else "normal"))
        for j,st in enumerate(stB[nm]): dot(ax,col_x0+j*dx,tyB(y),st,ms=13)
        if nm=="Gorgoderidae": ax.text(col_x0+dx+0.2,tyB(y)+0.2,"\u03c8",fontsize=9,color="#555",ha="left",va="center")
        ax.text(col_x0+4*dx+0.35,tyB(y),str(spp[nm]),fontsize=7.6,color="#555",va="center",ha="center")
    for j,g in enumerate(GENES): ax.text(col_x0+j*dx,tyB(nB-1)+1.1,g,ha="center",fontsize=9,fontweight="bold")
    ax.text(col_x0+4*dx+0.35,tyB(nB-1)+1.1,"spp.",ha="center",fontsize=7.5,color="#777")
    ax.text(-1.55,tyB(np.mean([leafyB[n] for n in ["Macrostomorpha","Polycladida","Proseriata/other","Tricladida"]])),
            "free-living",rotation=90,ha="center",va="center",fontsize=8,color="#2e7d32")
    tn=["Schistosomatidae","Aporocotylidae","Clinostomidae","Diplostomidae","Opisthorchiidae","Echinostomatidae",
        "Fasciolidae","Paramphistomidae","Pronocephalidae","Paragonimidae","Microphallidae","Dicrocoeliidae","Gorgoderidae"]
    ax.text(-1.55,tyB(np.mean([leafyB[n] for n in ["Monogenea","Cestoda"]+tn])),
            "Neodermata (parasitic)",rotation=90,ha="center",va="center",fontsize=8,color=ORANGE)
    _tby=[tyB(leafyB[n]) for n in tn]; _xbr=col_x0+4*dx+0.95
    ax.plot([_xbr,_xbr],[min(_tby),max(_tby)],color=ORANGE,lw=1.3)
    ax.plot([_xbr-0.09,_xbr],[min(_tby),min(_tby)],color=ORANGE,lw=1.3)
    ax.plot([_xbr-0.09,_xbr],[max(_tby),max(_tby)],color=ORANGE,lw=1.3)
    ax.text(_xbr+0.22,np.mean(_tby),"Trematoda (class) \u2014 13 families",rotation=90,ha="center",va="center",fontsize=7.8,color=ORANGE)
    rooty=tyB(ROOT_Y["y"])
    xmark(ax, txB(-0.25), rooty, ms=15)
    ax.text(txB(-0.25)-0.22, rooty, "HIF\u03b1 lost\n(phylum-wide,\n109 spp)", ha="right", va="center",
            fontsize=7.0, color=RED, bbox=BB, zorder=10)
    # Loss events under Dollo parsimony (genes ancestral to Bilateria; no regain)
    LOSSES=[("Macrostomorpha","EGLN + VHL"),("Polycladida","EGLN + VHL"),("Proseriata/other","EGLN + VHL"),
            ("Tricladida","EGLN + VHL"),("MonoCest","EGLN + VHL"),
            ("Diplostomida","EGLN"),("Schistosomatidae","VHL"),("Clinostomidae","VHL"),
            ("Microphallidae","EGLN + VHL"),("Gorgoderidae","EGLN")]
    for nm,lab in LOSSES:
        px,x,y=NODES[nm]
        mx=(x-0.55) if nm in leafyB else (px+x)/2
        xmark(ax, txB(mx), tyB(y), ms=10)
        ax.text(txB(mx), tyB(y)+0.36, lab, ha="center", va="bottom", fontsize=6.4, color=RED, bbox=BB, zorder=10)
    ax.set_title("A   Within Platyhelminthes: HIF\u03b1 lost phylum-wide; EGLN and VHL retained only in Trematoda and lost independently of each other",
                 loc="left",fontsize=11.5,fontweight="bold")
    ax.set_xlim(-1.8,col_x0+4*dx+2.1); ax.set_ylim(-1.0,tyB(nB-1)+1.7)

def draw_across(ax, subA):
    ax.axis("off"); nL=len(stateA)
    leafyA,txA,tyA,XTA=draw_tree(ax,treeA,0.0,3.3,0.0,1.0)
    hi=["Platyhelminthes","Brachionus plicatilis","Adineta ricciae","Tigriopus californicus","Amphibalanus amphitrite"]
    for nm in hi:
        y=leafyA[nm]; ax.plot([txA(XTA-0.6),txA(XTA)],[tyA(y),tyA(y)],color=ORANGE,lw=2.3,zorder=2)
    name_x=txA(XTA)+0.15; col_x0=name_x+3.1; dx=0.62
    for nm,y in leafyA.items():
        ax.text(name_x,tyA(y)+0.16,nm,fontsize=8.4,fontstyle="italic",va="center")
        ax.text(name_x,tyA(y)-0.26,subA[nm],fontsize=6.3,color="#777",va="center")
        for j,st in enumerate(stateA[nm]): dot(ax,col_x0+j*dx,tyA(y),st,ms=12)
    for j,g in enumerate(GENES): ax.text(col_x0+j*dx,tyA(nL-1)+0.95,g,ha="center",fontsize=9,fontweight="bold")
    ax.text(col_x0+1.5*dx,tyA(nL-1)+1.5,"canonical HIF module",ha="center",fontsize=7.5,fontstyle="italic",color="#555")
    ax.text(col_x0+3*dx,tyA(nL-1)+1.5,"parallel",ha="center",fontsize=7.5,fontstyle="italic",color="#555")
    lo=["Lottia gigantea","Octopus sinensis","Mytilus galloprovincialis","Capitella teleta","Lingula anatina"]
    ax.text(-0.30,tyA(np.mean([leafyA[n] for n in lo])),"Lophotrochozoa",rotation=90,ha="center",va="center",fontsize=7.6,color="#444")
    cr=["Daphnia pulex","Tigriopus californicus","Amphibalanus amphitrite"]
    ax.text(-0.30,tyA(np.mean([leafyA[n] for n in cr])),"Crustacea",rotation=90,ha="center",va="center",fontsize=7.6,color="#444")
    ax.set_title("B   The HIF pathway is conserved across protostomes but independently lost in rotifers, flatworms and some crustaceans",
                 loc="left",fontsize=11.5,fontweight="bold")
    ax.set_xlim(-0.6,col_x0+4*dx+0.6); ax.set_ylim(-0.7,tyA(nL-1)+2.0)

def main():
    subA={"Lottia gigantea":"Gastropoda","Octopus sinensis":"Cephalopoda","Mytilus galloprovincialis":"Bivalvia",
          "Capitella teleta":"Annelida","Lingula anatina":"Brachiopoda","Platyhelminthes":"focus of this study",
          "Brachionus plicatilis":"Rotifera, Monogononta","Adineta ricciae":"Rotifera, Bdelloidea",
          "Daphnia pulex":"Branchiopoda","Tigriopus californicus":"Copepoda","Amphibalanus amphitrite":"Cirripedia (barnacle)"}
    fig=plt.figure(figsize=(13.5,14.8))
    gs=fig.add_gridspec(2,1,height_ratios=[1.95,1.2],hspace=0.13,left=0.02,right=0.98,top=0.95,bottom=0.065)
    draw_platy(fig.add_subplot(gs[0]))
    draw_across(fig.add_subplot(gs[1]), subA)
    leg=[Line2D([0],[0],marker="o",color="none",markerfacecolor=TEAL,markersize=11,label="present / ortholog"),
         Line2D([0],[0],marker="o",color="none",markerfacecolor="white",markeredgecolor=OPEN_EC,markersize=11,label="absent (gene-model confirmed)"),
         Line2D([0],[0],marker=MarkerStyle("o",fillstyle="left"),color="none",markerfacecolor=TEAL,markeredgecolor=OPEN_EC,markersize=11,label="mosaic (lineage-dependent)"),
         Line2D([0],[0],marker="s",color="none",markerfacecolor="none",markeredgecolor=NA_EC,markersize=9,label="not assessed (n.a.)"),
         Line2D([0],[0],marker="X",color="none",markerfacecolor=RED,markeredgecolor="white",markersize=12,label="inferred loss event (gene named)"),
         Line2D([0],[0],marker="s",color="none",markerfacecolor=ORANGE,markeredgecolor="none",markersize=9,label="orange family: VHL retained without EGLN")]
    fig.legend(handles=leg,loc="lower center",ncol=6,frameon=False,fontsize=8.3,bbox_to_anchor=(0.5,0.012))
    fig.text(0.5,0.048,"Panel A: Trematoda shown at family level; other platyhelminth lineages at class / order level. Loss events placed by Dollo parsimony (no regain); "
             "\u03c8, EGLN survives only as a decayed fragment. Two unplaced trematode assemblies (Trematoda spp. TTU-O2C/O2S) omitted.",
             ha="center",fontsize=7.6,color="#666",fontstyle="italic")
    fig.text(0.5,0.036,"Panel B: one representative species per lineage; crustacean HIF-module states from Graham & Barreto (2020), "
             "ADO not assessed there (n.a.).",ha="center",fontsize=7.6,color="#666",fontstyle="italic")
    fig.suptitle("Summary figure.  Independent collapse of the HIF oxygen-sensing pathway in flatworms",
                 x=0.02,ha="left",fontsize=14,fontweight="bold",y=0.985)
    for ext in ("png","svg"):
        fig.savefig(os.path.join(HERE,f"Summary_figure.{ext}"),dpi=185,bbox_inches="tight",facecolor="white")
    plt.close(fig)

if __name__ == "__main__":
    main()
