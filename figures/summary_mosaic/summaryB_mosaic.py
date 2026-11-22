"""Summary figure panel B — HIF oxygen-sensing pathway P/A across 109 Platyhelminthes.
HIFalpha absent in all (per Fig 1 bHLH-PAS tree); EGLN/VHL = trematode-grade relic;
ADO = retained control (n.d. in 6 poor-assembly taxa). Lifestyle shown as a side bar."""
import pandas as pd, numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.lines import Line2D; from matplotlib.patches import Patch
mpl.rcParams.update({"font.family":"DejaVu Sans"})
tt=pd.read_csv("taxon_table_full.csv")
egln=pd.read_csv("Q24_taxon_panel_176.csv"); vhl=pd.read_csv("Q26_VHL_taxon_panel_159.csv")
pc=pd.read_csv("proteome_calls.csv"); sp=set(tt.species)
egln_present=((set(egln[egln.group=="Platyhelminthes"].species)|set(pc[(pc.gene=="EGLN")&(pc.call=="INTACT")].species.str.replace("_"," ")))&sp)
vhl_present =((set(vhl[vhl.group=="Platyhelminthes"].species)|set(pc[(pc.gene=="VHL")&(pc.call=="INTACT")].species.str.replace("_"," ")))&sp)
ado_nd={"Benedenia humboldti","Atriotaenia procyonis","Echinococcus oligarthrus",
        "Clonorchis sinensis","Phyllodistomum umblae","Schistosoma rodhaini"}
clade_order=["Macrostomorpha","Polycladida","Proseriata/other","Tricladida(land)",
             "Tricladida","Monogenea","Cestoda","Trematoda"]
tt["corder"]=tt.clade.map({c:i for i,c in enumerate(clade_order)})
tt=tt.sort_values(["corder","species"]).reset_index(drop=True)
free={"Macrostomorpha","Polycladida","Proseriata/other","Tricladida(land)","Tricladida"}
n=len(tt); genes=["HIFα","EGLN","VHL","ADO"]
TEAL="#1b7a74"; GREEN="#5a9e78"; ORANGE="#d2691e"; GREY="#b8b8b8"
fig,ax=plt.subplots(figsize=(7.6,15)); ax.set_ylim(n-0.5,-0.5); ax.set_xlim(-2.2,4.0)
for i,(_,r) in enumerate(tt.iterrows()):
    s=r.species
    ax.add_patch(plt.Rectangle((-2.0,i-0.45),0.5,0.9,color=GREEN if r.clade in free else ORANGE,lw=0))
    calls={"HIFα":"absent","EGLN":"present" if s in egln_present else "absent",
           "VHL":"present" if s in vhl_present else "absent","ADO":"nd" if s in ado_nd else "present"}
    for j,g in enumerate(genes):
        c=calls[g]
        if c=="present": ax.scatter(j,i,s=46,color=TEAL,zorder=3)
        elif c=="nd": ax.scatter(j,i,s=40,marker="s",color=GREY,zorder=3)
        else: ax.scatter(j,i,s=46,facecolor="white",edgecolor="#888",linewidth=0.9,zorder=3)
    ax.text(3.5,i,s,va="center",ha="left",fontsize=4.6,fontstyle="italic")
prev=None
for i,c in enumerate(tt.clade):
    if c!=prev:
        if i>0: ax.axhline(i-0.5,color="#cccccc",lw=0.6)
        prev=c
for c in clade_order:
    idx=np.where(tt.clade.values==c)[0]
    if len(idx): ax.text(-2.4,float(idx.mean()),c,va="center",ha="right",fontsize=7,fontweight="bold")
ax.set_xticks(range(4)); ax.set_xticklabels(genes,fontsize=10,fontweight="bold")
ax.xaxis.set_ticks_position("top"); ax.set_yticks([])
for s_ in ["top","right","left","bottom"]: ax.spines[s_].set_visible(False)
ax.tick_params(length=0)
leg=[Line2D([],[],marker="o",color="none",markerfacecolor=TEAL,markersize=6,label="present / ortholog"),
     Line2D([],[],marker="o",color="none",markerfacecolor="white",markeredgecolor="#888",markersize=6,label="absent"),
     Line2D([],[],marker="s",color="none",markerfacecolor=GREY,markersize=6,label="n.d. (poor assembly)"),
     Patch(fc=GREEN,label="free-living"),Patch(fc=ORANGE,label="parasitic (Neodermata)")]
ax.legend(handles=leg,loc="lower center",bbox_to_anchor=(0.35,-0.035),ncol=3,frameon=False,
          fontsize=5.6,handletextpad=0.3,columnspacing=0.9,markerscale=0.9)
ax.set_title("Presence / absence of the HIF oxygen-sensing pathway across 109 Platyhelminthes",
             fontsize=9.5,fontweight="bold",pad=16)
fig.savefig("summaryB_HIF_pathway_mosaic.png",dpi=300,bbox_inches="tight")
