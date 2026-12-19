"""Fig. S3 - EGLN remnant searches with positive controls. Data: S3_relic_search_data.csv"""
import os, csv, numpy as np, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle, Circle, Wedge
HERE=os.path.dirname(os.path.abspath(__file__))
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.labelsize":9,"xtick.labelsize":7,"ytick.labelsize":7,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":0.8})
d=list(csv.DictReader(open(os.path.join(HERE,"S3_relic_search_data.csv")))); EG,CT="#b2322b","#1b8a7a"; CAP=25; w=0.36; x=np.arange(len(d))
e=[-np.log10(float(r["egln_best_E"])) for r in d]; c=[-np.log10(float(r["control_E"])) for r in d]
fig,ax=plt.subplots(figsize=(7.2,3.5)); fig.subplots_adjust(left=0.08,right=0.985,top=0.86,bottom=0.2)
ax.bar(x-w/2,e,w,color=EG,zorder=3)
for i,r in enumerate(d):
    h=r["control_type"].startswith("length")
    ax.bar(i+w/2,min(c[i],CAP),w,color="white" if h else CT,edgecolor=CT,hatch="////" if h else None,lw=0.8,zorder=3)
    ax.text(i+w/2,min(c[i],CAP)+0.4,f"{c[i]:.0f} (bar cut)" if c[i]>CAP else f"{c[i]:.0f}",ha="center",va="bottom",fontsize=7,color="#12665b")
    if i: ax.text(i-0.02,max(e[i],1.3)+0.35,"N-term.",ha="right",va="bottom",fontsize=7,color=EG)
t=-np.log10(0.05); ax.axhline(t,ls="--",lw=0.7,color="#555",zorder=1); ax.text(4.47,t+0.25,"E = 0.05",fontsize=7,color="#555",va="bottom")
ax.annotate("catalytic-domain relic,\n3 premature stops\n(Fig. S4)",xy=(-w/2,e[0]),xytext=(-0.5,17.2),ha="left",va="bottom",fontsize=7,color=EG,arrowprops=dict(arrowstyle="-",color=EG,lw=0.7))
ax.set_xticks(x); ax.set_xticklabels([r["family"]+"\n"+"\n".join("$\\it{%s}$"%p for p in r["species"].split()) for r in d])
ax.set_ylabel("Strength of best hit, \u2212log$_{10}$ E"); ax.set_ylim(0,CAP+3); ax.set_xlim(-0.6,4.95)
fig.legend(handles=[Patch(color=EG,label="Best EGLN-like hit (ten EGLN queries)"),Patch(color=CT,label="Control, VHL in the same assembly"),Patch(facecolor="white",edgecolor=CT,hatch="////",label="Control, length-matched gene (VHL also lost)")],loc="upper center",ncol=3,fontsize=7,frameon=False,bbox_to_anchor=(0.52,0.985))
fig.savefig(os.path.join(HERE,"FigS3_EGLN_relic_search.png"),dpi=300)
