#!/usr/bin/env python3
"""Figure 3 - panel a redrawn after the December 2026 genome searches (proseriate and polyclad EGLN/VHL);
panels b and c are the unchanged, hand-labelled panels taken from the previous Figure3_combined.png.
Usage: python figure3_update.py <previous labelled Figure3_combined.png> <output.png>"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image
BASE,SMALL,TINY=8,7,6
RC={"font.family":"DejaVu Sans","font.size":BASE,"svg.fonttype":"none","pdf.fonttype":42,"lines.linewidth":0.8,"savefig.bbox":"standard"}
TEAL="#1b8a7a"; ORANGE_G="#e3820e"; RED="#c0392b"; OPEN_EC="#8a8a8a"; NS="#c6c6c6"; LABEL_OR="#e07b20"
L=lambda n:(n,[])
TREM=("Trematoda",[("Diplostomida",[L("Diplostomidae"),(None,[L("Aporocotylidae"),("SchistoClino",[L("Clinostomidae"),L("Schistosomatidae")])])]),
 # Plagiorchiida: Echinostomatidae + Fasciolidae, and the five-family clade, from the 163-gene tree (its two weak nodes drawn as a
 # polytomy); Paramphistomidae + Pronocephalidae after Olson et al. (2003), position within Plagiorchiida left unresolved
 (None,[(None,[L("Echinostomatidae"),L("Fasciolidae")]),(None,[L("Paramphistomidae"),L("Pronocephalidae")]),
   (None,[L("Opisthorchiidae"),L("Paragonimidae"),L("Microphallidae"),(None,[L("Dicrocoeliidae"),L("Gorgoderidae")])])])])
TREE=(None,[L("Macrostomorpha"),(None,[L("Polycladida"),(None,[L("Proseriata"),(None,[L("Tricladida"),(None,[TREM,("MonoCest",[L("Monogenea"),L("Cestoda")])])])])])])
P,A,N="present","absent","notscored"          # order: HIFa, EGLN, VHL, ADO
ST={"Macrostomorpha":(A,A,A,P),"Polycladida":(A,A,P,P),"Proseriata":(A,P,P,P),"Tricladida":(A,A,A,P),"Diplostomidae":(A,A,P,P),
 "Aporocotylidae":(A,A,P,P),"Clinostomidae":(A,A,A,P),"Schistosomatidae":(A,A,A,P),"Opisthorchiidae":(A,P,P,P),"Echinostomatidae":(A,P,P,P),
 "Fasciolidae":(A,P,P,P),"Paramphistomidae":(A,P,P,P),"Pronocephalidae":(A,P,P,P),"Paragonimidae":(A,P,P,P),"Microphallidae":(A,A,A,P),
 "Dicrocoeliidae":(A,P,P,P),"Gorgoderidae":(A,A,P,N),"Monogenea":(A,A,A,P),"Cestoda":(A,A,A,P)}
SPP={"Macrostomorpha":4,"Polycladida":3,"Proseriata":7,"Tricladida":12,"Diplostomidae":2,"Aporocotylidae":1,"Clinostomidae":1,"Schistosomatidae":16,
 "Opisthorchiidae":3,"Echinostomatidae":1,"Fasciolidae":3,"Paramphistomidae":1,"Pronocephalidae":1,"Paragonimidae":4,"Microphallidae":1,
 "Dicrocoeliidae":1,"Gorgoderidae":1,"Monogenea":8,"Cestoda":36}
GENES=["HIF\u03b1","EGLN","VHL","ADO"]
RANK={k:" (order)" for k in("Macrostomorpha","Polycladida","Proseriata","Tricladida")}; RANK.update({"Monogenea":" (class)","Cestoda":" (class)"})

def leaves(n): return [n[0]] if not n[1] else [x for k in n[1] for x in leaves(k)]
def named(n): return ([n] if n[0] else [])+[x for k in n[1] for x in named(k)]
def dollo(j):
    """Loss branches for gene j: the largest named clades in which no lineage keeps the gene (gene present at the root, no regain)."""
    out=[]
    def rec(n):
        if all(ST[x][j]!=P for x in leaves(n)): out.append(n); return
        for k in n[1]: rec(k)
    rec(TREE); return out

def draw_a(ax):
    ax.axis("off"); depth=lambda n:0 if not n[1] else 1+max(map(depth,n[1])); XT=depth(TREE)+0.6; sx=3.2/XT
    NODE={}; LY={}
    def rec(n,d,px):
        if not n[1]: y=len(LY); LY[n[0]]=y; x=XT
        else:
            x=d; ys=[rec(k,d+1,d) for k in n[1]]; y=np.mean(ys); ax.plot([x*sx]*2,[min(ys),max(ys)],color="k",lw=0.8,solid_capstyle="round",zorder=1)
        if px is not None: ax.plot([px*sx,x*sx],[y,y],color="k",lw=0.8,solid_capstyle="round",zorder=1)
        NODE[id(n)]=(px,x,y); return y
    ry=rec(TREE,0,None); ax.plot([-0.5*sx,0],[ry,ry],color="k",lw=0.8); nB=len(LY); top=nB-1
    nx=3.2+0.08; cx=nx+2.55; dx=0.48
    for nm,y in LY.items():
        keepsV=ST[nm][2]==P and ST[nm][1]!=P
        ax.text(nx,y,nm+RANK.get(nm,""),fontsize=SMALL,va="center",color=LABEL_OR if keepsV else "black")
        for j,s in enumerate(ST[nm]):
            kw={P:dict(mfc=TEAL,mec="none"),A:dict(mfc="white",mec=OPEN_EC,mew=0.7),N:dict(mfc=NS,mec=NS,marker="s",ms=4.6)}[s]
            ax.plot(cx+j*dx,y,**{**dict(marker="o",ms=5.6,ls="none",zorder=5),**kw})
        if nm=="Gorgoderidae": ax.text(cx+dx+0.13,y+0.22,"\u03c8",fontsize=TINY,color="#555",va="center")
        if nm=="Proseriata": ax.text(cx+dx+0.11,y+0.02,"\u00d72",fontsize=TINY,color="#333",va="center")
        ax.text(cx+4*dx+0.15,y,str(SPP[nm]),fontsize=TINY,color="#555",va="center",ha="center")
        if nm=="Monogenea": ax.text(cx+4*dx+0.215,y+0.12,"*",fontsize=TINY,color="#555",va="center",ha="left")
    for j,g in enumerate(GENES): ax.text(cx+j*dx,top+0.95,g,ha="center",fontsize=SMALL)
    ax.text(cx+4*dx+0.15,top+0.95,"spp.",ha="center",fontsize=TINY,color="#6b6b6b")
    tn=leaves(TREM); ax.text(-0.62,np.mean([LY[n] for n in RANK if n not in("Monogenea","Cestoda")]),"free-living",rotation=90,ha="center",va="center",fontsize=TINY,color="#2e7d32")
    ax.text(-0.62,np.mean([LY[n] for n in tn+["Monogenea","Cestoda"]]),"Neodermata (parasitic)",rotation=90,ha="center",va="center",fontsize=TINY,color=LABEL_OR)
    ty=[LY[n] for n in tn]; xb=cx+4*dx+0.45
    ax.plot([xb-0.06,xb,xb,xb-0.06],[min(ty),min(ty),max(ty),max(ty)],color=LABEL_OR,lw=0.8)
    ax.text(xb+0.14,np.mean(ty),"Trematoda (class), 13 families",rotation=90,ha="center",va="center",fontsize=TINY,color=LABEL_OR)
    ax.plot(-0.5*sx,ry,marker="X",ms=8,mfc=RED,mec="white",mew=0.6,zorder=9)
    E,V=dollo(1),dollo(2); ev={id(n) for n in E}; vv={id(n) for n in V}
    for lst,mk,other in((E,dict(marker="X",ms=6.5,mfc=ORANGE_G),vv),(V,dict(marker="v",ms=6.0,mfc=TEAL),ev)):
        for n in lst:
            px,x,y=NODE[id(n)]; both=id(n) in other; m=(XT-0.72) if not n[1] else (px+x)/2+(0.09 if both else 0)
            ax.plot(m*sx+((-0.062 if mk["marker"]=="X" else 0.062) if both else 0),y,mec="white",mew=0.5,ls="none",zorder=9,**mk)
    ax.set_xlim(-0.8,xb+0.35); ax.set_ylim(-0.8,top+1.5)
    K=dict(ls="none"); h=[Line2D([],[],marker="o",ms=5.6,mfc=TEAL,mec="none",label="present",**K),
       Line2D([],[],marker="o",ms=5.6,mfc="white",mec=OPEN_EC,mew=0.7,label="not detected",**K),
       Line2D([],[],marker="s",ms=4.6,mfc=NS,mec=NS,label="not scored (genome incomplete)",**K),
       Line2D([],[],marker="X",ms=7,mfc=RED,mec="white",label="HIF\u03b1 loss (all species)",**K),
       Line2D([],[],marker="X",ms=6.5,mfc=ORANGE_G,mec="white",label="EGLN loss",**K),
       Line2D([],[],marker="v",ms=6,mfc=TEAL,mec="white",label="VHL loss",**K),
       Line2D([],[],marker=r"$\psi$",ms=6,color="#555",mew=0.3,label="EGLN pseudogene fragment",**K),
       Line2D([],[],marker=r"$\times 2$",ms=8,color="#333",mew=0.2,label="two EGLN copies (A and B)",**K),
       Line2D([],[],marker="$*$",ms=4.5,color="#555",mew=0.2,label="one of the eight genomes not scored",**K),
       Patch(fc=LABEL_OR,ec="none",label="orange name, VHL kept without EGLN")]
    ax.legend(handles=h,loc="upper left",bbox_to_anchor=(0.0,0.012),ncol=4,frameon=False,fontsize=TINY,handletextpad=0.3,columnspacing=1.0,borderaxespad=0)
    ax.text(0.03,1.0,"HIF\u03b1 is absent from every lineage; EGLN and VHL survive in trematodes and proseriates, and VHL in polyclads",transform=ax.transAxes,fontsize=BASE,ha="left",va="bottom")
    return E,V,LY

def panel(W):
    plt.rcParams.update(RC); fig=plt.figure(figsize=(W/300,4.62)); ax=fig.add_axes([0.02,0.115,0.96,0.83]); r=draw_a(ax)
    fig.text(0.012,0.985,"a",fontsize=10,fontweight="bold",ha="left",va="top"); return fig,r

def main(old,out,cut=1338):
    o=Image.open(old).convert("RGB"); fig,r=panel(o.size[0]); fig.savefig(out+".a.png",dpi=300,facecolor="white"); a=Image.open(out+".a.png").convert("RGB")
    im=Image.new("RGB",(o.size[0],a.size[1]+o.size[1]-cut),"white"); im.paste(a,(0,0)); im.paste(o.crop((0,cut,o.size[0],o.size[1])),(0,a.size[1])); im.save(out,dpi=(300,300))
    return fig,r,a.size
if __name__=="__main__":
    import os; main(sys.argv[1],sys.argv[2]); os.remove(sys.argv[2]+".a.png")
