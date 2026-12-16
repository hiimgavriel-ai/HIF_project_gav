"""Render Figure 1 panel a (v2) from data/bhlhpas_presence_absence_v2.csv.
Run from repo root:  python figures/figure1_bhlhpas/figure1_matrix_v2.py"""
import pandas as pd, numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":8})
new=pd.read_csv("data/bhlhpas_presence_absence_v2.csv")
F=["HIFa","ARNT","CLOCK","BMAL","PER","SIM","AHR","NPAS"]
LAB={"HIFa":"HIFα","ARNT":"ARNT","CLOCK":"CLOCK","BMAL":"BMAL","PER":"PER","SIM":"SIM","AHR":"AHR","NPAS":"NPAS1/3"}
COL={"present":"#2E6FBF","tentative":"#F5C35C","absent":"#E9ECEF"}
order=["Macrostomorpha","Polycladida","Proseriata/other","Tricladida","Tricladida(land)","Monogenea","Trematoda","Cestoda"]
top_m,ax_h,bot_m=0.7875,15.925,0.42  # inches: title, matrix, legend
H=top_m+ax_h+bot_m
n=len(new); fig,ax=plt.subplots(figsize=(7.2,H))
for i,r in new.reset_index(drop=True).iterrows():
    for j,f in enumerate(F): ax.add_patch(Rectangle((j,i),1,1,facecolor=COL[r[f]],edgecolor="white",lw=0.6))
ax.set_xlim(0,len(F)); ax.set_ylim(n,0)
ax.set_yticks(np.arange(n)+0.5); ax.set_yticklabels([s.replace("_"," ") for s in new.species],fontstyle="italic",fontsize=5)
ax.set_xticks(np.arange(len(F))+0.5); ax.set_xticklabels([LAB[f] for f in F],fontsize=7)
ax.xaxis.tick_top(); ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
b=0
for c in order:
    k=(new.clade==c).sum()
    if b>0: ax.axhline(b,color="#222222",lw=0.9,clip_on=False)
    ax.text(len(F)+0.25,b+k/2,f"{c} (n={k})",va="center",ha="left",fontsize=7,fontweight="bold"); b+=k
fig.suptitle("bHLH-PAS retention across 109 Platyhelminthes: HIFα absent in every species;\nfull-length NPAS1/3, CLOCK and BMAL orthologs (and PER fragments) occur only in free-living lineages",x=0.06,ha="left",y=1-0.0875/H,fontsize=8)
h=[Patch(facecolor=COL["present"],label="present (bHLH + PAS-A + PAS-B ortholog)"),Patch(facecolor=COL["tentative"],label="tentative (fragmentary or divergent)"),Patch(facecolor=COL["absent"],edgecolor="#bbbbbb",label="not detected")]
fig.legend(handles=h,loc="lower center",ncol=3,frameon=False,fontsize=7,bbox_to_anchor=(0.5,0.0))
fig.subplots_adjust(left=0.30,right=0.74,top=1-top_m/H,bottom=bot_m/H)
fig.savefig("figures/figure1_bhlhpas/Figure1_matrix_v2.png",dpi=300,facecolor="white")
