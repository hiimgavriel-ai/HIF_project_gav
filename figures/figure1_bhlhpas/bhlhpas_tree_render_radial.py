"""Figure 1b (radial draft) - bHLH-PAS family tree (351 flatworm proteins + 27 refs)."""
import dendropy, matplotlib as mpl, matplotlib.pyplot as plt, numpy as np
from matplotlib.lines import Line2D
mpl.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","savefig.dpi":300})
palette={"HIFa":"#d62728","ARNT":"#1f77b4","CLOCK":"#9467bd","BMAL":"#8c564b",
         "PER":"#e377c2","SIM":"#2ca02c","AHR":"#ff7f0e","NPAS":"#17becf"}
fam=lambda l: l.split("  ")[0].strip()
is_q=lambda l:(len(l.split("  "))>=2 and l.split("  ")[1].strip().split(" ")[0] in ("P","G"))
t=dendropy.Tree.get(path="bhlhpas_family_tree.treefile",schema="newick")
t.reroot_at_midpoint(update_bipartitions=False); t.ladderize(ascending=True)
leaves=list(t.leaf_node_iter()); n=len(leaves)
GAP=22.0; SPAN=360.0-GAP; A0=90.0+SPAN/2.0
for i,l in enumerate(leaves): l._ang=np.deg2rad(A0-(i+0.5)/n*SPAN)
def ang(nd):
    if nd.is_leaf(): return nd._ang
    a=[ang(c) for c in nd.child_nodes()]; nd._ang=(min(a)+max(a))/2.0; return nd._ang
ang(t.seed_node); t.seed_node._r=0.0
for nd in t.preorder_node_iter():
    if nd.parent_node is not None: nd._r=nd.parent_node._r+(nd.edge.length or 0)
xy=lambda r,a:(r*np.cos(a), r*np.sin(a))
fig,ax=plt.subplots(figsize=(11,11))
for nd in t.preorder_node_iter():
    if nd.parent_node is not None:
        x0,y0=xy(nd.parent_node._r,nd._ang); x1,y1=xy(nd._r,nd._ang)
        ax.plot([x0,x1],[y0,y1],color="#999",lw=0.3,zorder=1)
    ch=nd.child_nodes()
    if ch:
        aa=np.linspace(min(c._ang for c in ch),max(c._ang for c in ch),40)
        ax.plot(nd._r*np.cos(aa),nd._r*np.sin(aa),color="#999",lw=0.3,zorder=1)
for l in leaves:
    lbl=l.taxon.label; f=fam(lbl); c=palette.get(f,"#333"); q=is_q(lbl); x,y=xy(l._r,l._ang)
    if f=="HIFa" and q: ax.scatter(x,y,s=50,facecolor="none",edgecolor="#d62728",linewidth=1.6,zorder=6)
    elif f=="HIFa": ax.scatter(x,y,s=70,marker="*",color="#d62728",zorder=6,edgecolor="k",linewidth=0.3)
    else: ax.scatter(x,y,s=6 if q else 28,color=c,marker="o" if q else "D",edgecolor="none" if q else "k",linewidth=0.3,zorder=4 if not q else 3)
rmax=max(l._r for l in leaves)
LABEL_ANGLE={"AHR":48.0,"NPAS":25.0}   # degrees; hand-placed lower on the right arm
for f,col in palette.items():
    angs=[l._ang for l in leaves if fam(l.taxon.label)==f and not is_q(l.taxon.label)]
    if angs:
        am=np.deg2rad(LABEL_ANGLE[f]) if f in LABEL_ANGLE else np.mean(angs)
        x,y=xy(rmax*1.12,am); rot=np.rad2deg(am)
        if np.cos(am)<0: rot+=180
        ax.text(x,y,f,color=col,fontsize=11,fontweight="bold",ha="center",va="center",rotation=rot,rotation_mode="anchor")
ax.set_aspect("equal"); ax.axis("off")
sb=0.5; ybar=-rmax*1.12
ax.plot([-rmax*0.5,-rmax*0.5+sb],[ybar,ybar],color="k",lw=1.6)
ax.text(-rmax*0.5+sb/2,ybar-rmax*0.04,"0.5 subs/site",ha="center",va="top",fontsize=8)
ax.set_title("bHLH-PAS family tree: 351 flatworm proteins + 27 references (LG+G, 1000 UFBoot)",loc="left",pad=4,fontsize=10)
leg=[Line2D([],[],marker="D",color="none",markerfacecolor=palette[f],markeredgecolor="k",markersize=5.5,label=f) for f in palette]
leg+=[Line2D([],[],marker="*",color="none",markerfacecolor="#d62728",markeredgecolor="k",markersize=8,label="HIFa reference"),
      Line2D([],[],marker="o",color="none",markerfacecolor="none",markeredgecolor="#d62728",markersize=7,label='"HIFa"-scored loci (n=4)')]
ax.legend(handles=leg,loc="upper left",bbox_to_anchor=(-0.02,1.0),fontsize=6.5,frameon=False,ncol=2,handletextpad=0.3,columnspacing=0.8,labelspacing=0.3)
fig.savefig("bhlhpas_family_tree_radial.png",dpi=250,bbox_inches="tight",facecolor="white")
print("rendered", n, "leaves, rmax=%.2f"%rmax)
