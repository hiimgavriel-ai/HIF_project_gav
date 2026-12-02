#!/usr/bin/env python3
"""Fig. S3 - EGLN remnant searches in four trematode families that lost EGLN, with positive controls.
Source: S3_relic_search_data.csv (from Q10_relic_search_summary.csv + Q10_vhl_relic_summary.csv).
EGLN = best tBLASTn hit of ten functional EGLN queries (E<=10), family-assigned against EGLN/OGFOD1/P4HA1/FIH/PLOD1.
Control = VHL tBLASTn in the same assembly, or (Atriophallophorus, VHL also lost) best length-matched control query."""
import os, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
HERE=os.path.dirname(os.path.abspath(__file__))
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"svg.fonttype":"none","pdf.fonttype":42,"axes.linewidth":0.6,
                     "xtick.labelsize":6,"ytick.labelsize":6})
EG,CT="#b2322b","#1b8a7a"; CAP=25
d=pd.read_csv(os.path.join(HERE,"S3_relic_search_data.csv"))
fig,ax=plt.subplots(figsize=(180/25.4,72/25.4)); x=np.arange(len(d)); w=0.38
e=-np.log10(d.egln_best_E); c=-np.log10(d.control_E)
ax.bar(x-w/2,e,w,color=EG,label="best EGLN-like hit")
for i,(v,t) in enumerate(zip(c,d.control_type)):
    hatch="////" if t.startswith("length") else None
    ax.bar(i+w/2,min(v,CAP),w,color=CT if not hatch else "white",edgecolor=CT,hatch=hatch,lw=0.8)
    if v>CAP: ax.text(i+w/2,CAP+0.4,f"{v:.0f}",ha="center",va="bottom",fontsize=6,color=CT)
ax.axhline(-np.log10(0.05),ls="--",lw=0.6,color="#555"); ax.text(-0.62,-np.log10(0.05)+0.3,"E = 0.05",fontsize=6,color="#555",ha="left")
r=d.iloc[0]; ax.annotate(f"catalytic-domain relic\n{r.egln_id_len.replace(' / ',' identity, ')}\n2 premature stops",xy=(0-w/2,e[0]),xytext=(-0.45,16.0),fontsize=6,color=EG,
            arrowprops=dict(arrowstyle="-",color=EG,lw=0.6))
for i,rr in d.iterrows():
    if i>0: ax.text(i-w/2,e[i]+0.4,"N-term.",ha="center",fontsize=5.5,color=EG)
ax.set_xticks(x); ax.set_xticklabels([f"{r.family}\n$\\it{{{r.species.split()[0][0]}.}}$ $\\it{{{r.species.split()[1]}}}$\ncontig N50 {r.contig_N50_kb} kb" for _,r in d.iterrows()],fontsize=6)
ax.set_ylabel("detection strength, −log$_{10}$ E",fontsize=7); ax.set_ylim(0,CAP+3)
for s in ["top","right"]: ax.spines[s].set_visible(False)
ax.legend(handles=[Patch(color=EG,label="best EGLN-like hit (ten EGLN queries)"),Patch(color=CT,label="positive control, VHL in the same assembly"),
                   Patch(facecolor="white",edgecolor=CT,hatch="////",label="positive control, length-matched query (VHL also lost)")],
          loc="upper right",fontsize=6,frameon=False)
for ext in ("pdf","svg","png"): fig.savefig(os.path.join(HERE,f"FigS3_EGLN_relic_search.{ext}"),dpi=300,bbox_inches="tight",facecolor="white")
