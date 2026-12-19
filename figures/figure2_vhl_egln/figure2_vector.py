#!/usr/bin/env python3
"""Figure 2 (vector) - VHL and EGLN retention in Platyhelminthes.
a  VHL presence strip (108 spp) + collapsed VHL gene tree (191 proteins, both ancient VHL types)
b  EGLN presence strip (108 spp) + collapsed EGLN gene tree (196 proteins drawn)
c  Exon structure of EGLN and VHL in Clonorchis sinensis and Opisthorchis viverrini
Species list: Americanaplana fernaldi left out (its genome looks like a proseriate); Hausera hauseri counted as a
planarian; all planarians shown as one order; Benedenia humboldti not scored (genome incomplete).
Trees: EGLN, mafft --addfragments --keeplength onto the earlier alignment; VHL, mafft --localpair --maxiterate 1000, columns
with under 40% occupancy removed; iqtree -m Q.INSECT+R7 -B 1000 -alrt 1000 -seed 1.
Changed since the last version: the VHL tree now holds both VHL types (16 sequences added), with type 1 bracketed.
Both are drawn midpoint-rooted; the EGLN outgroups (OGFOD1, P4HA1) were in the inference but are not drawn.
Inputs: figure2_presence_108spp.csv, VHL_191.treefile, VHL_taxon_panel_191.csv, EGLN_198.treefile,
        EGLN_taxon_panel_198.csv, exon_coords.csv
Outputs: Figure2.png, .pdf, .svg (180 mm wide; fonts 8/7/6 pt)."""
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
PRES="#1b8a7a"; NSC="#ffffff"; ABS="#e3e6e8"; VHL_C="#1b8a7a"; EGLN_C="#e3820e"
CLADES=["Macrostomorpha","Polycladida","Proseriata","Tricladida","Monogenea","Cestoda","Trematoda"]
SHOW={}
norm=lambda s: re.sub(r"[^a-z0-9]","",str(s).lower())
spp_of=lambda g,s: "Platyhelminthes" if g=="Platyhelminthes" else (s if s in SPP else "non-Bilateria")

def strip(ax,tt,gene,labels=True):
    v=tt[gene].map({"not detected":0,"not scored":1,"present":2}).values.reshape(-1,1)
    for i in np.where(v[:,0]==1)[0]: ax.add_patch(Rectangle((-0.5,i-0.5),1,1,fc=NSC,ec="#777",hatch="//////",lw=0,zorder=3))
    ax.imshow(v,cmap=ListedColormap([ABS,NSC,PRES]),aspect="auto",vmin=0,vmax=2,interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(0.5)
    prev=None
    for i,c in enumerate(tt.clade):
        if c!=prev and i>0: ax.axhline(i-0.5,color="#263238",lw=0.7,zorder=5)
        prev=c
    if labels:
        for c in CLADES:
            idx=np.where(tt.clade.values==c)[0]
            if len(idx): ax.text(-0.75,float(idx.mean()),SHOW.get(c,c),va="center",ha="right",fontsize=S)
    ax.set_title(f"{gene}\n{int((v==2).sum())}/{len(tt)}",fontsize=M,pad=3)

FLAT={"Platyhelminthes","Proseriata","Polycladida","Tricladida"}   # "Platyhelminthes" in the panel tables = the trematodes
def split_support(t):
    """SH-aLRT/UFBoot label of every split of the unrooted input tree, keyed by either side."""
    allt=frozenset(l.taxon.label for l in t.leaf_node_iter()); d={}
    for nd in t.postorder_internal_node_iter():
        if nd.label:
            ls=frozenset(l.taxon.label for l in nd.leaf_iter()); d[ls]=d[allt-ls]=nd.label
    return d

def KEY(t,M_):
    """Extra node to label: the clade joining the trematodes to the proseriates (EGLN: to their copy A)."""
    lv=[l for l in t.leaf_node_iter()]; pro=[l for l in lv if M_(l.taxon.label)[1]=="Proseriata"]
    if any("_A__" in l.taxon.label for l in pro): pro=[l for l in pro if "_A__" in l.taxon.label]
    if not pro: return []
    m=t.mrca(taxa=[l.taxon for l in lv if M_(l.taxon.label)[1]=="Platyhelminthes"]+[l.taxon for l in pro])
    return [m] if m._grp<=FLAT else []

# one gene from each of seven invertebrates with two EGLN genes; with proseriate copy B they define the second EGLN type
TYPE2=["Aplysia_californica__A0ABM0JJ41","Branchiostoma_floridae__A0A9J7MIP7","Magallana_gigas__A0A8W8I341","Lingula_anatina__A0A1S3JXY0",
       "Pomacea_canaliculata__A0A2T7NY57","Saccoglossus_kowalevskii__A0A1B1JCE5","Strongylocentrotus_purpuratus__A0A221C9F3"]
# type 1 VHL of the invertebrates that carry both types
TYPE1V=["Dreissena_polymorpha__XP_052228677v1",
        "Gigantopelta_aegis__XP_041369257v1",
        "Haliotis_rufescens__XP_046360994v1",
        "Littorina_saxatilis__XP_070177068v1",
        "Mercenaria_mercenaria__XP_045196823v2",
        "Mizuhopecten_yessoensis__A0A210PIH5",
        "Pecten_maximus__XP_033732286v1",
        "Pomacea_canaliculata__A0A2T7NMT0",
        "Lingula_anatina__XP_013413378v1"]
def tree(ax,treefile,panel_csv,gene,root,xcap=None,xr=1.42):
    t=dendropy.Tree.get(path=P(treefile),schema="newick",preserve_underscores=True)
    panel=pd.read_csv(P(panel_csv))
    meta={norm(r.tag):(spp_of(r.group,r.superphylum),r.group) for _,r in panel.iterrows()}
    M_=lambda l: meta.get(norm(l),("non-Bilateria","?"))
    sup=split_support(t)
    if root=="midpoint_no_paralogs":                 # outgroups help inference but split up on ~13-substitution branches: not drawn
        para=[l.taxon for l in t.leaf_node_iter() if M_(l.taxon.label)[1]=="paralog"]; pl=frozenset(x.label for x in para)
        sup={k-pl:v for k,v in sup.items() if len(k-pl)>1}; t.prune_taxa(para)
    t.is_rooted=True
    t.reroot_at_midpoint(update_bipartitions=False)
    t.ladderize(ascending=True)
    for nd in t.postorder_node_iter():
        if nd.is_leaf(): nd._grp={M_(nd.taxon.label)[1]}; nd._nt=1
        else: nd._grp=set().union(*[c._grp for c in nd.child_nodes()]); nd._nt=sum(c._nt for c in nd.child_nodes())
    coll=lambda nd:(not nd.is_leaf()) and len(nd._grp)==1 and not (nd._grp&FLAT) and nd._nt>=2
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
    isflat=lambda nd: nd._grp<=FLAT
    OR=SPP["Platyhelminthes"]; labs=lambda nd: frozenset(l.taxon.label for l in nd.leaf_iter())
    tops=[nd for nd in t.preorder_node_iter() if isflat(nd) and not (nd.parent_node is not None and isflat(nd.parent_node))]
    fx=lambda f: cap*(-0.02+f*(xr+0.02)); shade=0.932 if gene=="EGLN" else 1.0   # fraction of the panel width that is shaded; the bracket sits to its right
    for nd in tops:
        ys=[l._y for l in nd.leaf_iter()]; ax.axhspan(min(ys)-0.5,max(ys)+0.5,color=OR,alpha=0.12,zorder=0,lw=0,xmax=shade)
    trem=[l for l in t.leaf_node_iter() if M_(l.taxon.label)[1]=="Platyhelminthes"]; tm=t.mrca(taxa=[l.taxon for l in trem])
    assert tm._grp=={"Platyhelminthes"}, "trematodes are not one clade"
    ax.text(fx(shade)-0.02*cap,min(l._y for l in trem)-0.3,f"Trematoda ({len(trem)})",fontsize=S,color=OR,va="top",ha="right",zorder=8)
    for l in t.leaf_node_iter():                       # name every free-living flatworm sequence
        g=M_(l.taxon.label)[1]
        if g in FLAT-{"Platyhelminthes"}:
            sp=l.taxon.label.split("__")[0].split("_"); cp=f" {sp[2]}" if len(sp)>2 else ""
            ax.text(cx(l._x)+0.015*cap,l._y,f"$\\it{{{sp[0]}}}${cp} ({g})",fontsize=4.8,va="center",ha="left",color="#8a3f0c",zorder=8)
    extra=[]
    if gene=="EGLN":
        want=set(TYPE2)|{l.taxon.label for l in t.leaf_node_iter() if "_B__" in l.taxon.label}
        m2=t.mrca(taxa=[l.taxon for l in t.leaf_node_iter() if l.taxon.label in want]); extra=[m2]; global T2INFO
        T2INFO=(m2._nt,sup.get(labs(m2)),sorted(m2._grp)); rows=[]
        def rowys(nd):
            if isdl(nd): rows.append(nd._y)
            else: [rowys(c) for c in nd.child_nodes()]
        rowys(m2); rows=sorted(rows); nb=sorted(l._y for l in m2.leaf_iter() if "_B__" in l.taxon.label); rest=[y for y in rows if y not in nb]
        assert max(nb)<min(rest), "proseriate copy B is not a block of rows"
        xb=fx(0.953)
        for ys,lab in ((nb,"proseriates"),(rest,"other\ninvertebrates")):     # one inner bracket per group
            ax.plot([fx(0.941),xb,xb,fx(0.941)],[min(ys)-0.35,min(ys)-0.35,max(ys)+0.35,max(ys)+0.35],color="#444",lw=0.7,zorder=8)
            ax.text(fx(0.963),np.mean(ys),lab,rotation=90,fontsize=S,va="center",ha="left",multialignment="center",linespacing=1.0,color="#333",zorder=8)
        xo=fx(1.047); ax.plot([xo,xo],[min(rows)-0.35,max(rows)+0.35],color="#444",lw=0.7,zorder=8,clip_on=False)
        ax.text(fx(1.057),np.mean(rows),"second EGLN gene (type 2)",rotation=90,fontsize=S,va="center",ha="left",color="#333",zorder=8)
    if gene=="VHL":                                    # type 1 VHL: the clade of the two-type molluscs' first gene
        m1=t.mrca(taxa=[l.taxon for l in t.leaf_node_iter() if l.taxon.label in TYPE1V]); extra=[m1]; rows=[]
        assert not (m1._grp&FLAT), "type 1 clade holds flatworms"
        def rowv(nd):
            if isdl(nd): rows.append(nd._y)
            else: [rowv(c) for c in nd.child_nodes()]
        rowv(m1); xb=fx(0.965)
        ax.plot([fx(0.953),xb,xb,fx(0.953)],[min(rows)-0.35,min(rows)-0.35,max(rows)+0.35,max(rows)+0.35],color="#444",lw=0.7,zorder=8,clip_on=False)
        ax.text(fx(0.975),np.mean(rows),"type 1 VHL gene",rotation=90,fontsize=S,va="center",ha="left",color="#333",zorder=8)
        print("type 1 VHL clade:",m1._nt,sup.get(labs(m1)),sorted(m1._grp))
    shown=[]
    for nd in {id(x):x for x in tops+[tm]+extra+[n for n in t.preorder_internal_node_iter() if n in KEY(t,M_)]}.values():
        if nd.is_leaf(): continue
        lab=sup.get(labs(nd))
        if not lab: continue
        dn=nd.parent_node is not None and nd.parent_node._y<nd._y      # put the label on the side the parent branch does not use
        if gene=="VHL" and nd in extra: ax.text(nd._x-0.015*cap,nd._y+0.35,lab,fontsize=5.5,ha="right",va="top",color="#000",zorder=7)
        elif nd._x<0.28*cap: ax.text(nd._x+0.025*cap,nd._y,lab,fontsize=5.5,ha="left",va="center",color="#000",zorder=7)
        else: ax.text(nd._x-0.01*cap,nd._y+(0.35 if dn else -0.35),lab,fontsize=5.5,ha="right",va="top" if dn else "bottom",color="#000",zorder=7)
        ax.scatter(nd._x,nd._y,s=10,marker="D",color="k",zorder=7,lw=0); shown.append((lab,nd._nt))
    ax.set_xlim(-0.02*cap,cap*xr); ax.set_xticks(range(0,int(cap)+1)); ax.set_ylim(N+0.5,-1.5); ax.set_yticks([])
    for s in ["top","right","left"]: ax.spines[s].set_visible(False)
    ax.set_xlabel("substitutions / site",fontsize=S,labelpad=1)
    return shown,N,ntr[0],len(trem)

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
    tt=pd.read_csv(P("figure2_presence_108spp.csv"))
    tt["o"]=tt.clade.map({c:i for i,c in enumerate(CLADES)}); tt=tt.sort_values(["o","species"]).reset_index(drop=True)
    FW,FH=180/25.4,222/25.4
    fig=plt.figure(figsize=(FW,FH))
    lab,stw,trw=0.80/FW,0.17/FW,2.50/FW; x0=0.0; ytop,ybot=0.950,0.255
    xa_s=x0+lab; xa_t=xa_s+stw+0.012; xb_s=xa_t+trw+lab-0.04; xb_t=xb_s+stw+0.012
    a1=fig.add_axes([xa_s,ybot,stw,ytop-ybot]); a2=fig.add_axes([xa_t,ybot,trw-0.012,ytop-ybot])
    b1=fig.add_axes([xb_s,ybot,stw,ytop-ybot]); b2=fig.add_axes([xb_t,ybot,min(trw,0.995-xb_t),ytop-ybot])
    strip(a1,tt,"VHL"); strip(b1,tt,"EGLN")
    rv=tree(a2,"VHL_191.treefile","VHL_taxon_panel_191.csv","VHL","midpoint")
    re_=tree(b2,"EGLN_198.treefile","EGLN_taxon_panel_198.csv","EGLN","midpoint_no_paralogs",xr=1.80)
    a2.set_title("VHL gene tree, 191 proteins",fontsize=M,pad=3)
    b2.set_title("EGLN gene tree, 196 proteins",fontsize=M,pad=3)
    c=fig.add_axes([0.0,0.065,1.0,0.125]); exons(c,pd.read_csv(P("exon_coords.csv")))
    h1=[Rectangle((0,0),1,1,fc=PRES,ec="#555",lw=0.3,label="present"),Rectangle((0,0),1,1,fc=ABS,ec="#555",lw=0.3,label="not detected"),Rectangle((0,0),1,1,fc=NSC,ec="#777",hatch="//////",lw=0.3,label="not scored")]
    h2=[Line2D([],[],marker="o",color="none",markerfacecolor=c_,markeredgewidth=0,markersize=4.5,label=k) for k,c_ in SPP.items()]
    h3=[Line2D([],[],marker="D",color="none",markerfacecolor="k",markeredgewidth=0,markersize=3.5,label="SH-aLRT/UFBoot")]
    fig.legend(handles=h1+h2+h3,loc="lower center",bbox_to_anchor=(0.5,0.0),ncol=9,fontsize=S,frameon=False,
               handlelength=1.0,handleheight=0.9,handletextpad=0.3,columnspacing=1.0)
    fig.text(0.005,0.985,"a",fontsize=L+2,fontweight="bold",va="top")
    fig.text(xb_s-lab+0.03,0.985,"b",fontsize=L+2,fontweight="bold",va="top")
    fig.text(0.005,0.205,"c",fontsize=L+2,fontweight="bold",va="top")
    fig.savefig(P("Figure2.png"),dpi=400); fig.savefig(P("Figure2.pdf")); fig.savefig(P("Figure2.svg"))
    print("VHL tree: support",rv[0],"rows",rv[1],"truncated",rv[2],"trematode seqs",rv[3])
    print("EGLN tree: support",re_[0],"rows",re_[1],"truncated",re_[2],"trematode seqs",re_[3])

print("second-type clade:",T2INFO)
