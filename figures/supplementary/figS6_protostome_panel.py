#!/usr/bin/env python3
"""Fig. S6 - HIF pathway presence across protostomes (panel B of the former summary figure), no embedded title.
Reuses draw_across() and the state table from ../summary_figure/summary_figure.py."""
import os, sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","summary_figure"))
import summary_figure as sf
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.markers import MarkerStyle
plt.rcParams.update({"svg.fonttype":"none","pdf.fonttype":42})
subA={"Lottia gigantea":"Gastropoda","Octopus sinensis":"Cephalopoda","Mytilus galloprovincialis":"Bivalvia",
      "Capitella teleta":"Annelida","Lingula anatina":"Brachiopoda","Platyhelminthes":"focus of this study",
      "Brachionus plicatilis":"Rotifera, Monogononta","Adineta ricciae":"Rotifera, Bdelloidea",
      "Daphnia pulex":"Branchiopoda","Tigriopus californicus":"Copepoda","Amphibalanus amphitrite":"Cirripedia (barnacle)"}
fig=plt.figure(figsize=(150/25.4,130/25.4)); ax=fig.add_axes([0.02,0.12,0.96,0.86])
sf.draw_across(ax,subA); ax.set_title("",loc="left"); ax.set_title("")
for t in ax.texts:
    t.set_fontsize(t.get_fontsize()*0.75)
    if t.get_text()=="canonical HIF module": t.set_x(t.get_position()[0]-0.35); t.set_fontsize(5.5)
    if t.get_text()=="parallel": t.set_x(t.get_position()[0]+0.2); t.set_fontsize(5.5)
leg=[Line2D([0],[0],marker="o",color="none",markerfacecolor=sf.TEAL,markersize=8,label="present / ortholog"),
     Line2D([0],[0],marker="o",color="none",markerfacecolor="white",markeredgecolor=sf.OPEN_EC,markersize=8,label="absent"),
     Line2D([0],[0],marker=MarkerStyle("o",fillstyle="left"),color="none",markerfacecolor=sf.TEAL,markeredgecolor=sf.OPEN_EC,markersize=8,label="mosaic (lineage-dependent)"),
     Line2D([0],[0],marker="s",color="none",markerfacecolor="none",markeredgecolor=sf.NA_EC,markersize=7,label="not assessed (n.a.)")]
fig.legend(handles=leg,loc="lower center",ncol=4,frameon=False,fontsize=6.5,bbox_to_anchor=(0.5,0.02))
fig.text(0.5,0.0,"One representative species per lineage; crustacean HIF-module states from Graham & Barreto (2020); ADO not assessed there.",ha="center",fontsize=6,color="#666")
for ext in ("pdf","svg","png"): fig.savefig(os.path.join(HERE,f"FigS6_protostome_HIF_pathway.{ext}"),dpi=300,bbox_inches="tight",facecolor="white")
