"""Fig. S6 - HIF pathway genes in flatworms and other spiralians. Data: S6_states.csv. Schematic tree after Lu et al. (2017)."""
import os, csv, numpy as np, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle, Circle, Wedge
HERE=os.path.dirname(os.path.abspath(__file__))
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.labelsize":9,"xtick.labelsize":7,"ytick.labelsize":7,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":0.8})
R=list(csv.DictReader(open(os.path.join(HERE,"S6_states.csv")))); TE,ED="#1b7a6c","#6b6b6b"
Y=[i+(0.35 if i>=4 else 0)+(0.35 if i>=6 else 0) for i in range(len(R))]; xt=5.4; XG=[10.9,13.4,15.9,18.4]
fig,ax=plt.subplots(figsize=(7.2,5.3)); fig.subplots_adjust(left=0.005,right=0.995,top=0.995,bottom=0.005)
L=lambda x,y: ax.plot(x,y,color="#222",lw=1.3,solid_capstyle="round",zorder=1)
def node(x,kids):
    ys=[k[1] for k in kids]; L([x,x],[min(ys),max(ys)])
    for k in kids: L([x,k[0]],[k[1],k[1]])
    return x,(min(ys)+max(ys))/2
T=[(xt,y) for y in Y]; gn=node(2.9,T[:4]); ro=node(3.4,T[4:6]); lo=node(3.1,[node(4.2,T[6:8]),node(4.2,T[8:11])]); rt=node(0.8,[gn,node(1.8,[ro,lo])]); L([0.35,0.8],[rt[1]]*2)
def pie(x,y,r,f):
    ax.add_patch(Circle((x,y),r,facecolor=TE if f==1 else "white",edgecolor=ED,lw=1,zorder=3))
    if 0<f<1: ax.add_patch(Wedge((x,y),r,270,270+360*f,facecolor=TE,edgecolor="none",zorder=4))
for r,y in zip(R,Y):
    ax.text(xt+0.2,y-0.17,r["group"],va="center",fontweight="bold" if r["group"]=="Platyhelminthes" else "normal")
    ax.text(xt+0.2,y+0.23,r["label"],fontsize=7,va="center",color="#555",style="italic" if r["label"][0].isupper() else "normal")
    for x,g in zip(XG,("HIFa","EGLN","VHL","ADO")):
        v=r[g]; f=1 if v=="all lineages" else int(v.split("/")[0])/int(v.split("/")[1]); pie(x,y,0.27,f); ax.text(x+0.42,y,"\u2020" if v=="all lineages" else v,fontsize=7,va="center",color="#333")
for x,g in zip(XG,("HIF\u03b1","EGLN","VHL","ADO")): ax.text(x,-0.8,g,ha="center",va="center",fontsize=9)
ax.plot([10.2,16.8],[-1.2,-1.2],color="#777",lw=0.8); ax.text(13.5,-1.3,"HIF pathway",ha="center",va="bottom",fontsize=7,color="#555"); yb=Y[-1]+1.15
for x,f,t in ((5.6,1,"found in all genomes searched"),(11.6,.25,"found in some"),(15.2,0,"not found")): pie(x,yb,0.2,f); ax.text(x+0.35,yb,t,fontsize=7,va="center")
ax.set_aspect("equal"); ax.set_xlim(0,20.2); ax.set_ylim(yb+0.4,-1.85); ax.axis("off")
fig.savefig(os.path.join(HERE,"FigS6_protostome_HIF_pathway.png"),dpi=300)
