"""Figure 2 - VHL & EGLN retention (P/A strips) + collapsed gene trees, one unified style.
Panels a=VHL, b=EGLN. Shared 5-way superphylum palette; Platyhelminthes(Trematoda) clade
kept expanded and highlighted orange; same-lineage clades collapsed to triangles; EGLN long
paralog branches truncated with // marks. Presence reconstructed from the gene's tree panel
(ortholog recovered) OR proteome_calls==INTACT.
Inputs: taxon_table_full.csv, proteome_calls.csv,
        VHL_165.treefile + VHL_taxon_panel_165.csv (159 UniProt + 6 genome-derived trematode VHLs),
        Q24_EGLN_176.treefile + Q24_taxon_panel_176.csv
(swap the EGLN treefile+panel here to use the 210-taxon expanded-outgroup version)."""
import dendropy, matplotlib as mpl, matplotlib.pyplot as plt, numpy as np, pandas as pd, re
from matplotlib.lines import Line2D; from matplotlib.patches import Polygon
from matplotlib.colors import ListedColormap; from PIL import Image
mpl.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","savefig.dpi":300})
SPP={"Lophotrochozoa":"#9b1b5a","Ecdysozoa":"#3b6fb5","Deuterostomia":"#1f8a8a","non-Bilateria":"#8a9a2b","Platyhelminthes":"#d2691e"}
TEAL="#1b7a74"; CLADES=["Macrostomorpha","Polycladida","Proseriata/other","Tricladida(land)","Tricladida","Monogenea","Cestoda","Trematoda"]
FREE={"Macrostomorpha","Polycladida","Proseriata/other","Tricladida(land)","Tricladida"}
norm=lambda s: re.sub(r"[^a-z0-9]","",str(s).lower())
spp_of=lambda g,s: "Platyhelminthes" if g=="Platyhelminthes" else (s if s in SPP else "non-Bilateria")

def present_set(gene, panel, pc, sp109):
    return ((set(panel[panel.group=="Platyhelminthes"].species)|
             set(pc[(pc.gene==gene)&(pc.call=="INTACT")].species.str.replace("_"," ")))&sp109)

def strip(tt, present, gene, fname):
    v=tt.species.isin(present).astype(int).values.reshape(-1,1)
    fig,ax=plt.subplots(figsize=(1.7,9.2))
    ax.imshow(v,cmap=ListedColormap(["#eceff1",TEAL]),aspect="auto",vmin=0,vmax=1)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_yticks(np.arange(-.5,len(tt),1),minor=True)
    ax.grid(which="minor",color="white",lw=0.4); ax.tick_params(which="minor",length=0)
    prev=None
    for i,c in enumerate(tt.clade):
        if c!=prev:
            if i>0: ax.axhline(i-0.5,color="#263238",lw=1.1)
            prev=c
    for c in CLADES:
        idx=np.where(tt.clade.values==c)[0]
        if len(idx): ax.text(-0.72,float(idx.mean()),c,va="center",ha="right",fontsize=8,fontweight="bold")
    ax.set_xlim(-0.5,0.5); ax.set_title(f"{gene}\n{int(v.sum())}/109",fontsize=12,fontweight="bold",pad=6)
    fig.savefig(fname,dpi=300,bbox_inches="tight"); plt.close(fig)

def render_collapsed(treefile,panel_csv,gene,nprot,outfile,root="midpoint",xcap=None):
    t=dendropy.Tree.get(path=treefile,schema="newick"); t.is_rooted=True
    panel=pd.read_csv(panel_csv)
    meta={norm(r.tag):(spp_of(r.group,r.superphylum),r.group) for _,r in panel.iterrows()}
    M=lambda l: meta.get(norm(l),("non-Bilateria","?"))
    if root=="paralog":
        para=[l.taxon for l in t.leaf_node_iter() if M(l.taxon.label)[1]=="paralog"]
        if para:
            mr=t.mrca(taxa=para)
            if mr is not t.seed_node and mr.edge: t.reroot_at_edge(mr.edge,update_bipartitions=False)
        else: t.reroot_at_midpoint(update_bipartitions=False)
    else: t.reroot_at_midpoint(update_bipartitions=False)
    t.ladderize(ascending=True)
    for nd in t.postorder_node_iter():
        if nd.is_leaf(): nd._grp={M(nd.taxon.label)[1]}; nd._nt=1
        else: nd._grp=set().union(*[c._grp for c in nd.child_nodes()]); nd._nt=sum(c._nt for c in nd.child_nodes())
    coll=lambda nd:(not nd.is_leaf()) and len(nd._grp)==1 and ("Platyhelminthes" not in nd._grp) and nd._nt>=2
    maxl=lambda nd: coll(nd) and not (nd.parent_node is not None and coll(nd.parent_node))
    t.seed_node._x=0.0
    for nd in t.preorder_node_iter():
        if nd.parent_node is not None: nd._x=nd.parent_node._x+(nd.edge.length or 0)
    cnt=[0]; isdl=lambda nd: nd.is_leaf() or maxl(nd)
    def assign(nd):
        if isdl(nd): nd._y=cnt[0]; cnt[0]+=1
        else:
            for c in nd.child_nodes(): assign(c)
            nd._y=np.mean([c._y for c in nd.child_nodes()])
    assign(t.seed_node); N=cnt[0]
    xmax=max(nd._x for nd in t.leaf_node_iter()); cap=xcap or xmax; cx=lambda x: min(x,cap)
    fig,ax=plt.subplots(figsize=(6.8,9.4)); W=0.045*cap
    def draw(nd):
        if nd.parent_node is not None:
            ax.plot([cx(nd.parent_node._x),cx(nd._x)],[nd._y,nd._y],color="#888",lw=0.4,zorder=1)
            if nd._x>cap:
                for dx in (-0.016,-0.008): ax.plot([cap+dx*cap,cap+(dx+0.008)*cap],[nd._y+0.6,nd._y-0.6],color="#555",lw=0.7,zorder=6)
        if isdl(nd):
            if nd.is_leaf():
                ax.scatter(cx(nd._x),nd._y,s=11,color=SPP[M(nd.taxon.label)[0]],zorder=4)
                if nd._x>cap: ax.text(cap+0.02*cap,nd._y,f"{list(nd._grp)[0]} ({nd._x:.0f})",va="center",ha="left",fontsize=4.6,color="#777")
            else:
                sp=M(next(nd.leaf_iter()).taxon.label)[0]
                ax.add_patch(Polygon([(cx(nd._x),nd._y),(cx(nd._x)+W,nd._y-0.45),(cx(nd._x)+W,nd._y+0.45)],closed=True,facecolor=SPP[sp],edgecolor="#555",lw=0.3,zorder=3))
                ax.text(cx(nd._x)+W+0.01*cap,nd._y,f"{list(nd._grp)[0]} ({nd._nt})",va="center",ha="left",fontsize=5.0,color="#333")
        else:
            ch=nd.child_nodes(); ax.plot([cx(nd._x),cx(nd._x)],[min(c._y for c in ch),max(c._y for c in ch)],color="#888",lw=0.4,zorder=1)
            for c in ch: draw(c)
    draw(t.seed_node)
    platy=[l for l in t.leaf_node_iter() if M(l.taxon.label)[0]=="Platyhelminthes"]
    mr=t.mrca(taxa=[l.taxon for l in platy]); ys=[lf._y for lf in mr.leaf_iter()]
    ax.axhspan(min(ys)-0.5,max(ys)+0.5,color=SPP["Platyhelminthes"],alpha=0.12,zorder=0)
    ax.text(cap*1.26,np.mean(ys),"Platyhelminthes\n(Trematoda)",fontsize=7.5,fontweight="bold",color=SPP["Platyhelminthes"],va="center")
    ax.set_xlim(-0.02*cap,cap*1.45); ax.set_ylim(N+0.5,-3.5); ax.set_yticks([])
    for s in ["top","right","left"]: ax.spines[s].set_visible(False)
    ax.set_xlabel("substitutions / site",fontsize=7)
    note=" (2 long branches truncated //)" if xcap and xmax>cap else ""
    ax.set_title(f"{gene} - {nprot} proteins (Q.INSECT+R7, 1000 UFBoot); clades collapsed{note}",fontsize=7.6,loc="left")
    ax.legend(handles=[Line2D([],[],marker="o",color="none",markerfacecolor=c,markersize=6,label=k) for k,c in SPP.items()],
              loc="upper center",bbox_to_anchor=(0.5,-0.055),ncol=5,fontsize=6,frameon=False,handletextpad=0.25,columnspacing=0.8)
    fig.savefig(outfile,dpi=300,bbox_inches="tight"); plt.close(fig)

if __name__=="__main__":
    tt=pd.read_csv("taxon_table_full.csv"); pc=pd.read_csv("proteome_calls.csv"); sp109=set(tt.species)
    vp=pd.read_csv("VHL_taxon_panel_165.csv"); ep=pd.read_csv("Q24_taxon_panel_176.csv")
    tt["o"]=tt.clade.map({c:i for i,c in enumerate(CLADES)}); tt=tt.sort_values(["o","species"]).reset_index(drop=True)
    strip(tt, present_set("VHL",vp,pc,sp109), "VHL","vhl_strip.png")
    strip(tt, present_set("EGLN",ep,pc,sp109),"EGLN","egln_strip.png")
    render_collapsed("VHL_165.treefile","VHL_taxon_panel_165.csv","VHL",165,"vhl_tree.png","midpoint",None)
    render_collapsed("Q24_EGLN_176.treefile","Q24_taxon_panel_176.csv","EGLN",176,"egln_tree.png","paralog",7.0)
    imgs=[Image.open(f) for f in ["vhl_strip.png","vhl_tree.png","egln_strip.png","egln_tree.png"]]
    fig=plt.figure(figsize=(13,14.3))
    gs=fig.add_gridspec(2,2,width_ratios=[1,4.3],wspace=0.02,hspace=0.07,top=0.93,bottom=0.01,left=0.01,right=0.99)
    for (r,c,letter),im in zip([(0,0,"a"),(0,1,None),(1,0,"b"),(1,1,None)],imgs):
        ax=fig.add_subplot(gs[r,c]); ax.imshow(im); ax.axis("off")
        if letter: ax.text(-0.02,1.0,letter,transform=ax.transAxes,fontsize=20,fontweight="bold",va="top")
    fig.suptitle("Figure 2.  VHL and EGLN survive only as a relic within Trematoda,\nlost in Cestoda, Monogenea and all free-living flatworms",fontsize=12.5,fontweight="bold",y=0.985)
    fig.savefig("Figure2_VHL_EGLN.png",dpi=200,bbox_inches="tight")
