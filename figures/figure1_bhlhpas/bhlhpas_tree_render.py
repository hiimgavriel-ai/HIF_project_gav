"""Figure 1b - bHLH-PAS family tree (351 flatworm proteins + 27 refs).
Renders from bhlhpas_family_tree.treefile: colored tip markers by family, HIFa refs as
stars, the 4 'HIFa'-scored loci as open red circles (they group with NPAS, not HIFa).
Legend placed in top-left headroom so it does not overlap the tips."""
import dendropy, matplotlib as mpl, matplotlib.pyplot as plt, numpy as np
from matplotlib.lines import Line2D
mpl.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","savefig.dpi":300})
palette={"HIFa":"#d62728","ARNT":"#1f77b4","CLOCK":"#9467bd","BMAL":"#8c564b",
         "PER":"#e377c2","SIM":"#2ca02c","AHR":"#ff7f0e","NPAS":"#17becf"}
fam=lambda l: l.split("  ")[0].strip()
is_q=lambda l:(len(l.split("  "))>=2 and l.split("  ")[1].strip().split(" ")[0] in ("P","G"))
t=dendropy.Tree.get(path="bhlhpas_family_tree.treefile",schema="newick")
t.reroot_at_midpoint(update_bipartitions=False); t.ladderize(ascending=True)
leaves=list(t.leaf_node_iter())
for i,l in enumerate(leaves): l._y=i
def yp(n):
    if n.is_leaf(): return n._y
    ys=[yp(c) for c in n.child_nodes()]; n._y=(min(ys)+max(ys))/2; return n._y
yp(t.seed_node); t.seed_node._x=0.0
for n in t.preorder_node_iter():
    if n.parent_node is not None: n._x=n.parent_node._x+(n.edge.length or 0)
fig,ax=plt.subplots(figsize=(7.2,13.4))
for n in t.preorder_node_iter():
    if n.parent_node is not None: ax.plot([n.parent_node._x,n._x],[n._y,n._y],color="#999",lw=0.3,zorder=1)
    ch=n.child_nodes()
    if ch: ax.plot([n._x,n._x],[min(c._y for c in ch),max(c._y for c in ch)],color="#999",lw=0.3,zorder=1)
for l in leaves:
    lbl=l.taxon.label; f=fam(lbl); c=palette.get(f,"#333"); q=is_q(lbl)
    if f=="HIFa" and q: ax.scatter(l._x,l._y,s=46,facecolor="none",edgecolor="#d62728",linewidth=1.5,zorder=6)
    elif f=="HIFa": ax.scatter(l._x,l._y,s=60,marker="*",color="#d62728",zorder=6,edgecolor="k",linewidth=0.3)
    else: ax.scatter(l._x,l._y,s=4 if q else 24,color=c,marker="o" if q else "D",edgecolor="none" if q else "k",linewidth=0.3,zorder=4 if not q else 3)
xmax=max(l._x for l in leaves)
for f,col in palette.items():
    ys=[l._y for l in leaves if fam(l.taxon.label)==f and not is_q(l.taxon.label)]
    if ys: ax.text(xmax*1.02,np.mean(ys),f,color=col,fontsize=8,fontweight="bold",va="center")
ax.set_xlim(-0.05,xmax*1.2); ax.set_ylim(len(leaves)+0.5,-6); ax.set_yticks([])
for s in ["top","right","left"]: ax.spines[s].set_visible(False)
ax.set_xlabel("substitutions / site")
ax.set_title("bHLH-PAS family tree: 351 flatworm proteins + 27 references (LG+G, 1000 UFBoot)",loc="left",pad=2)
leg=[Line2D([],[],marker="D",color="none",markerfacecolor=palette[f],markeredgecolor="k",markersize=5.5,label=f) for f in palette]
leg+=[Line2D([],[],marker="*",color="none",markerfacecolor="#d62728",markeredgecolor="k",markersize=8,label="HIFa reference"),
      Line2D([],[],marker="o",color="none",markerfacecolor="none",markeredgecolor="#d62728",markersize=7,label='"HIFa"-scored loci (n=4)')]
ax.legend(handles=leg,loc="upper left",bbox_to_anchor=(0.0,1.0),fontsize=5.6,frameon=False,ncol=2,handletextpad=0.3,columnspacing=0.8,labelspacing=0.3)
fig.savefig("bhlhpas_family_tree.png",dpi=300,bbox_inches="tight")
