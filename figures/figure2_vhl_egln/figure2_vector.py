#!/usr/bin/env python3
"""Figure 2 (vector) - VHL and EGLN retention in Platyhelminthes.
a  VHL presence strip (109 spp) + collapsed VHL gene tree (165 proteins)
b  EGLN presence strip (109 spp) + collapsed EGLN gene tree (176 proteins)
c  Exon structure of EGLN and VHL in Clonorchis sinensis and Opisthorchis viverrini
Inputs: taxon_table_full.csv, proteome_calls.csv, VHL_165.treefile, VHL_taxon_panel_165.csv,
        Q24_EGLN_176.treefile, Q24_taxon_panel_176.csv, exon_coords.csv
Outputs: Figure2.pdf / .svg / .png  (180 mm wide; fonts 8/7/6 pt)."""
import os, re, dendropy, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
HERE=os.path.dirname(os.path.abspath(__file__)); P=lambda f: os.path.join(HERE,f)
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"svg.fonttype":"none","pdf.fonttype":42,
                     "axes.linewidth":0.6,"xtick.major.width":0.6,"xtick.labelsize":6})
L,M,S=8,7,6
SPP={"Lophotrochozoa":"#9b1b5a","Ecdysozoa":"#3b6fb5","Deuterostomia":"#1f8a8a","non-Bilateria":"#8a9a2b","Platyhelminthes":"#d2691e"}
PRES="#1b8a7a"; ABS="#e3e6e8"; VHL_C="#1b8a7a"; EGLN_C="#e3820e"
CLADES=["Macrostomorpha","Polycladida","Proseriata/other","Tricladida(land)","Tricladida","Monogenea","Cestoda","Trematoda"]
SHOW={"Tricladida(land)":"Tricladida (land)"}
norm=lambda s: re.sub(r"[^a-z0-9]","",str(s).lower())
spp_of=lambda g,s: "Platyhelminthes" if g=="Platyhelminthes" else (s if s in SPP else "non-Bilateria")

def present_set(gene,panel,pc,sp109):
    return ((set(panel[panel.group=="Platyhelminthes"].species)|
             set(pc[(pc.gene==gene)&(pc.call=="INTACT")].species.str.replace("_"," ")))&sp109)

def strip(ax,tt,present,gene,labels=True):
    v=tt.species.isin(present).astype(int).values.reshape(-1,1)
    ax.imshow(v,cmap=ListedColormap([ABS,PRES]),aspect="auto",vmin=0,vmax=1,interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(0.5)
    prev=None
    for i,c in enumerate(tt.clade):
        if c!=prev and i>0: ax.axhline(i-0.5,color="#263238",lw=0.7)
        prev=c
    if labels:
        for c in CLADES:
            idx=np.where(tt.clade.values==c)[0]
            if len(idx): ax.text(-0.75,float(idx.mean()),SHOW.get(c,c),va="center",ha="right",fontsize=S)
    ax.set_title(f"{gene}\n{int(v.sum())}/109",fontsize=M,pad=3)

def platy_support(t,M_):
    """Support (SH-aLRT/UFBoot) of the branch separating the flatworm sequences, read on the unrooted input tree."""
    pl={l.taxon.label for l in t.leaf_node_iter() if M_(l.taxon.label)[0]=="Platyhelminthes"}
    allt={l.taxon.label for l in t.leaf_node_iter()}
    for nd in t.postorder_internal_node_iter():
        ls={l.taxon.label for l in nd.leaf_iter()}
        if (ls==pl or allt-ls==pl) and nd.label: return nd.label
    return None

def tree(ax,treefile,panel_csv,gene,root,xcap=None):
    t=dendropy.Tree.get(path=P(treefile),schema="newick",preserve_underscores=True)
    panel=pd.read_csv(P(panel_csv))
    meta={norm(r.tag):(spp_of(r.group,r.superphylum),r.group) for _,r in panel.iterrows()}
    M_=lambda l: meta.get(norm(l),("non-Bilateria","?"))
    sup=platy_support(t,M_)
    t.is_rooted=True
    if root=="paralog":
        para=[l.taxon for l in t.leaf_node_iter() if M_(l.taxon.label)[1]=="paralog"]
        mr=t.mrca(taxa=para)
        if mr is not t.seed_node and mr.edge: t.reroot_at_edge(mr.edge,update_bipartitions=False)
    else: t.reroot_at_midpoint(update_bipartitions=False)
    t.ladderize(ascending=True)
    for nd in t.postorder_node_iter():
        if nd.is_leaf(): nd._grp={M_(nd.taxon.label)[1]}; nd._nt=1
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
    W=0.05*cap; ntr=[0]
    def draw(nd):
        if nd.parent_node is not None:
            ax.plot([cx(nd.parent_node._x),cx(nd._x)],[nd._y,nd._y],color="#888",lw=0.4,zorder=1)
            if nd._x>cap:
                ntr[0]+=1
                for dx in (-0.03,-0.015): ax.plot([cap+dx*cap,cap+(dx+0.012)*cap],[nd._y+0.5,nd._y-0.5],color="#555",lw=0.6,zorder=6)
        if isdl(nd):
            if nd.is_leaf():
                ax.scatter(cx(nd._x),nd._y,s=5,color=SPP[M_(nd.taxon.label)[0]],zorder=4,lw=0)
            else:
                sp=M_(next(nd.leaf_iter()).taxon.label)[0]
                ax.add_patch(Polygon([(cx(nd._x),nd._y),(cx(nd._x)+W,nd._y-0.42),(cx(nd._x)+W,nd._y+0.42)],closed=True,
                                     facecolor=SPP[sp],edgecolor="#555",lw=0.25,zorder=3))
                ax.text(cx(nd._x)+W+0.012*cap,nd._y,f"{list(nd._grp)[0]} ({nd._nt})",va="center",ha="left",fontsize=4.8,color="#333")
        else:
            ch=nd.child_nodes(); ax.plot([cx(nd._x)]*2,[min(c._y for c in ch),max(c._y for c in ch)],color="#888",lw=0.4,zorder=1)
            for c in ch: draw(c)
    draw(t.seed_node)
    platy=[l.taxon for l in t.leaf_node_iter() if M_(l.taxon.label)[0]=="Platyhelminthes"]
    mr=t.mrca(taxa=platy); ys=[lf._y for lf in mr.leaf_iter()]
    ax.axhspan(min(ys)-0.5,max(ys)+0.5,color=SPP["Platyhelminthes"],alpha=0.12,zorder=0,lw=0)
    ax.text(cap*1.40,min(ys)-0.3,f"Trematoda ({len(platy)})",fontsize=S,color=SPP["Platyhelminthes"],va="top",ha="right",zorder=8)
    if sup:
        ax.text(mr._x-0.01*cap,mr._y-0.6,sup.replace("/"," / "),fontsize=5.5,ha="right",va="bottom",color="#000",zorder=7)
        ax.scatter(mr._x,mr._y,s=10,marker="D",color="k",zorder=7,lw=0)
    ax.set_xlim(-0.02*cap,cap*1.42); ax.set_ylim(N+0.5,-1.5); ax.set_yticks([])
    for s in ["top","right","left"]: ax.spines[s].set_visible(False)
    ax.set_xlabel("substitutions / site",fontsize=S,labelpad=1)
    return sup,N,ntr[0],len(platy)

def exons(ax,df):
    rows=[("Clonorchis sinensis","EGLN"),("Opisthorchis viverrini","EGLN"),("Clonorchis sinensis","VHL"),("Opisthorchis viverrini","VHL")]
    H=0.42
    for i,(sp,g) in enumerate(rows):
        d=df[(df.species==sp)&(df.gene==g)].sort_values("exon"); strand=d.strand.iloc[0]
        if strand=="+": o=d.start.min(); ex=[(r.start-o,r.end-o+1) for _,r in d.iterrows()]
        else: o=d.end.max(); ex=[(o-r.end,o-r.start+1) for _,r in d.iterrows()]
        y=-i; col=EGLN_C if g=="EGLN" else VHL_C; span=max(e for _,e in ex)
        ax.plot([0,span/1000],[y,y],color="#555",lw=0.9,zorder=1)
        for s,e in ex: ax.add_patch(Rectangle((s/1000,y-H/2),(e-s)/1000,H,facecolor=col,edgecolor="k",lw=0.4,zorder=3))
        ax.text(-0.25,y,g,ha="right",va="center",fontsize=M,color=col)
        ax.text(-1.15,y,sp,ha="right",va="center",fontsize=S,style="italic")
        lens=[e-s for s,e in ex]; introns=[ex[k+1][0]-ex[k][1] for k in range(len(ex)-1)]
        istr=", ".join(f"{x/1000:.1f} kb" if x>=1000 else f"{x} bp" for x in introns)
        ax.text(span/1000+0.25,y,f"{len(ex)} exons, intron{'s' if len(introns)>1 else ''} {istr}",
                va="center",ha="left",fontsize=S,color="#333")
    ax.set_ylim(-3.6,0.6); ax.set_xlim(-4.6,14.6); ax.set_yticks([])
    for s in ["top","right","left"]: ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_bounds(0,10); ax.set_xticks(range(0,11,2))
    ax.set_xlabel("kb from start codon",fontsize=S,labelpad=1)

if __name__=="__main__":
    tt=pd.read_csv(P("taxon_table_full.csv")); pc=pd.read_csv(P("proteome_calls.csv")); sp109=set(tt.species)
    vp=pd.read_csv(P("VHL_taxon_panel_165.csv")); ep=pd.read_csv(P("Q24_taxon_panel_176.csv"))
    tt["o"]=tt.clade.map({c:i for i,c in enumerate(CLADES)}); tt=tt.sort_values(["o","species"]).reset_index(drop=True)
    FW,FH=180/25.4,222/25.4
    fig=plt.figure(figsize=(FW,FH))
    lab,stw,trw=0.80/FW,0.17/FW,2.50/FW; x0=0.0; ytop,ybot=0.950,0.255
    xa_s=x0+lab; xa_t=xa_s+stw+0.012; xb_s=xa_t+trw+lab-0.04; xb_t=xb_s+stw+0.012
    a1=fig.add_axes([xa_s,ybot,stw,ytop-ybot]); a2=fig.add_axes([xa_t,ybot,trw,ytop-ybot])
    b1=fig.add_axes([xb_s,ybot,stw,ytop-ybot]); b2=fig.add_axes([xb_t,ybot,min(trw,0.995-xb_t),ytop-ybot])
    strip(a1,tt,present_set("VHL",vp,pc,sp109),"VHL"); strip(b1,tt,present_set("EGLN",ep,pc,sp109),"EGLN")
    rv=tree(a2,"VHL_165.treefile","VHL_taxon_panel_165.csv","VHL","midpoint")
    re_=tree(b2,"Q24_EGLN_176.treefile","Q24_taxon_panel_176.csv","EGLN","paralog",7.0)
    a2.set_title("VHL gene tree, 165 proteins",fontsize=M,pad=3)
    b2.set_title("EGLN gene tree, 176 proteins",fontsize=M,pad=3)
    c=fig.add_axes([0.0,0.065,1.0,0.125]); exons(c,pd.read_csv(P("exon_coords.csv")))
    h1=[Rectangle((0,0),1,1,fc=PRES,ec="#555",lw=0.3,label="present"),Rectangle((0,0),1,1,fc=ABS,ec="#555",lw=0.3,label="not detected")]
    h2=[Line2D([],[],marker="o",color="none",markerfacecolor=c_,markeredgewidth=0,markersize=4.5,label=k) for k,c_ in SPP.items()]
    h3=[Line2D([],[],marker="D",color="none",markerfacecolor="k",markeredgewidth=0,markersize=3.5,label="SH-aLRT / UFBoot")]
    fig.legend(handles=h1+h2+h3,loc="lower center",bbox_to_anchor=(0.5,0.0),ncol=8,fontsize=S,frameon=False,
               handlelength=1.0,handleheight=0.9,handletextpad=0.3,columnspacing=1.0)
    fig.text(0.005,0.985,"a",fontsize=L+2,fontweight="bold",va="top")
    fig.text(xb_s-lab+0.03,0.985,"b",fontsize=L+2,fontweight="bold",va="top")
    fig.text(0.005,0.205,"c",fontsize=L+2,fontweight="bold",va="top")
    for ext in ("pdf","svg","png"): fig.savefig(P(f"Figure2.{ext}"),dpi=600 if ext=="png" else None)
    print("VHL tree: support",rv[0],"rows",rv[1],"truncated",rv[2],"trematode seqs",rv[3])
    print("EGLN tree: support",re_[0],"rows",re_[1],"truncated",re_[2],"trematode seqs",re_[3])
