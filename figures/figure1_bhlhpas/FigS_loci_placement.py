#!/usr/bin/env python3
"""
Supplementary - placement of the four 'HIFa'-scored loci.
Shows the four loci nest WITHIN NPAS (UFBoot 100), not within the HIFa clade,
directly from bhlhpas_family_tree.treefile. Output: FigS_HIFa_loci_placement.png
"""
import os, numpy as np, dendropy, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
matplotlib.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","pdf.fonttype":42})
from matplotlib.lines import Line2D
HERE=os.path.dirname(os.path.abspath(__file__))
fam=lambda l: l.split("  ")[0].strip()
is_q=lambda l:(len(l.split("  "))>=2 and l.split("  ")[1].strip().split(" ")[0] in ("P","G"))
pal={"HIFa":"#d62728","NPAS":"#17becf","SIM":"#2ca02c"}
t=dendropy.Tree.get(path=os.path.join(HERE,"bhlhpas_family_tree.treefile"),schema="newick",suppress_internal_node_taxa=True)
t.reroot_at_midpoint(update_bipartitions=False)
L=list(t.leaf_node_iter())
loci=[l for l in L if fam(l.taxon.label)=="HIFa" and is_q(l.taxon.label)]
ml=t.mrca(taxa=[l.taxon for l in loci])
keep=set(x.taxon for x in ml.leaf_iter())
for l in L:
    if (not is_q(l.taxon.label)) and fam(l.taxon.label) in ("HIFa","NPAS","SIM"): keep.add(l.taxon)
sub=t.extract_tree_with_taxa(taxa=list(keep))
lv=list(sub.leaf_node_iter())
for i,l in enumerate(lv): l._y=i
def yp(n):
    if n.is_leaf(): return n._y
    ys=[yp(c) for c in n.child_nodes()]; n._y=(min(ys)+max(ys))/2; return n._y
yp(sub.seed_node); sub.seed_node._x=0
for n in sub.preorder_node_iter():
    if n.parent_node is not None: n._x=n.parent_node._x+(n.edge.length or 0)
fig,ax=plt.subplots(figsize=(180/25.4,150/25.4))
for n in sub.preorder_node_iter():
    if n.parent_node is not None: ax.plot([n.parent_node._x,n._x],[n._y,n._y],color="#888",lw=0.8)
    ch=n.child_nodes()
    if ch:
        ax.plot([n._x,n._x],[min(c._y for c in ch),max(c._y for c in ch)],color="#888",lw=0.8)
        if n.label and n.parent_node is not None:
            try:
                ax.text(n._x-0.008,n._y-0.18,n.label,fontsize=6,color="#000",ha="right",va="bottom")
            except: pass
xmax=max(l._x for l in lv)
for l in lv:
    lab=l.taxon.label; f=fam(lab); q=is_q(lab); c=pal.get(f,"#333"); nm=lab.split("  ")[1] if "  " in lab else lab
    if f=="HIFa" and q:
        ax.scatter(l._x,l._y,s=70,facecolor="none",edgecolor="#d62728",linewidth=1.8,zorder=6)
        ax.text(l._x+xmax*0.015,l._y,nm.replace("G ","").replace(" con","")+"  [scored HIFα]",fontsize=6.5,va="center",color="#d62728")
    else:
        ax.scatter(l._x,l._y,s=22 if not q else 7,color=c,marker="D" if not q else "o",edgecolor="k" if not q else "none",linewidth=0.3,zorder=5)
        if not q: ax.text(l._x+xmax*0.015,l._y,nm+"  (ref)",fontsize=6.5,va="center",color=c)
        else: ax.text(l._x+xmax*0.015,l._y,nm.replace("G ","").replace("P ","").replace(" con","").replace(" amb"," (ambiguous)").replace("  "," "),fontsize=6,va="center",color="#333",style="italic")
ax.set_xlim(-0.03,xmax*1.5); ax.set_ylim(len(lv)+0.5,-1.5); ax.axis("off")
ax.plot([0,0.5],[len(lv)+0.1,len(lv)+0.1],color="k",lw=1.4); ax.text(0.25,len(lv)+0.7,"0.5 substitutions / site",ha="center",fontsize=6)
leg=[Line2D([],[],marker="D",color="none",markerfacecolor=pal[f],markeredgecolor="k",markersize=6,label=f.replace("HIFa","HIFα")+" reference") for f in ("HIFa","NPAS","SIM")]
leg+=[Line2D([],[],marker="o",color="none",markerfacecolor="#17becf",markeredgecolor="none",markersize=5,label="NPAS flatworm query"),
      Line2D([],[],marker="o",color="none",markerfacecolor="none",markeredgecolor="#d62728",markersize=8,label="HIFα-scored locus (n = 4)")]
ax.legend(handles=leg,loc="lower right",fontsize=6,frameon=False)
ax.text(0.0,1.0,"numbers at nodes, UFBoot (%)",transform=ax.transAxes,fontsize=6,color="#444",va="bottom")
for ext in ("pdf","svg","png"): fig.savefig(os.path.join(HERE,f"FigS1_HIFa_loci_placement.{ext}"),dpi=300,bbox_inches="tight",facecolor="white")
if __name__=="__main__": pass
