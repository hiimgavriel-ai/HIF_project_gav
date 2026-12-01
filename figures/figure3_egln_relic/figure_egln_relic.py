#!/usr/bin/env python3
"""Phyllodistomum umblae EGLN relic vs control Dicrocoelium dendriticum EGLN (CAH8462522.1, 391 aa).
a: full-length control schematic (Fe2OG domain 244-377 and catalytic H272, D274, H354, R368 transferred
   from human EGLN1 Q9GZT9 by pairwise alignment); relic window 239-309; two premature stops.
b: residue alignment (identity 33/74 = 44.6%; similarity BLOSUM62>0 46/74 = 62%).
Outputs: Figure3_EGLN_relic.{png,svg,pdf}.  Deps: matplotlib, biopython."""
import os, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio.Align import substitution_matrices
HERE=os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"svg.fonttype":"none","pdf.fonttype":42})
D="TGLPGKIDSRSWAALSVYKRH--SSSIEEPIGYVAHY"+"DN-PEELSDGRLLSIMYYLNPQWESSWGGNLILWPPG"   # control 239-309
P="TGDPILFNIRSCAYLSVHKCA*ICGHPEACVGHVTHY"+"DNLIISYSDDRVLTVLYFVNPSW*TNYGDRLILWPPG"   # P. umblae relic
B=substitution_matrices.load("BLOSUM62")
def cls(d,p):
    if p=="*": return "stop"
    if d=="-" or p=="-": return "gap"
    if d==p: return "id"
    return "sim" if B[d][p]>0 else "mm"
C=[cls(d,p) for d,p in zip(D,P)]; n=len(D); ident=C.count("id"); sim=ident+C.count("sim")
coord=[];k=238
for d in D:
    if d!="-": k+=1; coord.append(k)
    else: coord.append(None)
stop_dpos=[(coord[i] or coord[i-1]) for i,c in enumerate(C) if c=="stop"]
fe_cols=[coord.index(272),coord.index(274)]
TEAL="#1b6f6f"; LT="#a8cfcf"; GAPC="#e4e4e4"; STOP="#b2412f"; EDGE="#cfcfcf"; DOM="#d9e8e8"; WIN="#b2412f"
FILL={"id":TEAL,"sim":LT,"mm":"white","gap":GAPC,"stop":STOP}; TXT={"id":"white","sim":"#123","mm":"#333","gap":"#555","stop":"white"}
L=391; W=37; rows=[(0,W),(W,n)]
fig=plt.figure(figsize=(7.2,3.1))
gl=fig.add_axes([0.02,0.08,0.31,0.72]); gr=fig.add_axes([0.38,0.08,0.61,0.70])
gl.set_xlim(-6,L+12); gl.set_ylim(-2.45,3.0); gl.axis("off")
yc,yr=1.35,-0.05
gl.text(1,yc+1.00,"Control: $\\it{Dicrocoelium}$ $\\it{dendriticum}$ EGLN",ha="left",va="bottom",fontsize=8)
gl.text(1,yc+0.72,"intact, full length (391 aa; CAH8462522.1)",ha="left",va="bottom",fontsize=6,color="#555")
gl.text(377,yc+0.24,"Fe2OG domain",ha="right",va="bottom",fontsize=6,color="#355")
gl.add_patch(Rectangle((1,yc-0.18),L,0.36,fc="#f4f4f4",ec="#888",lw=0.6))
gl.add_patch(Rectangle((244,yc-0.18),377-244+1,0.36,fc=DOM,ec="#888",lw=0.6))
for pos in (272,274,354,368): gl.plot([pos,pos],[yc-0.18,yc+0.18],color=TEAL,lw=0.9)
gl.text(1,yc-0.28,"1",ha="center",va="top",fontsize=6,color="#555"); gl.text(L,yc-0.28,str(L),ha="center",va="top",fontsize=6,color="#555")
gl.add_patch(Rectangle((239,yr-0.18),309-239+1,0.36,fc="white",ec=WIN,lw=0.9))
for s in stop_dpos: gl.plot([s,s],[yr-0.18,yr+0.18],color=STOP,lw=1.6)
for xx in (239,309): gl.plot([xx,xx],[yr+0.18,yc-0.18],color=WIN,lw=0.6,ls=(0,(2,2)))
gl.text(274,yr-0.28,"aligned region 239\u2013309",ha="center",va="top",fontsize=6,color=WIN)
gl.text(1,yr-0.72,"$\\it{Phyllodistomum}$ $\\it{umblae}$",ha="left",va="top",fontsize=8,color=WIN)
gl.text(1,yr-1.05,"genomic EGLN fragment",ha="left",va="top",fontsize=6,color="#555")
gl.plot([6,26],[-1.95,-1.95],color=TEAL,lw=0.9); gl.text(34,-1.95,"catalytic residues (H272, D274, H354, R368)",va="center",fontsize=6,color="#333")
gl.plot([16,16],[-2.4,-2.2],color=STOP,lw=1.6); gl.text(34,-2.3,"premature stop codon",va="center",fontsize=6,color="#333")
gr.axis("off"); gr.set_xlim(-0.5,W+0.5); gr.set_ylim(-4.6,1.3)
for r,(a,b) in enumerate(rows):
    y0=-r*2.6
    for j,i in enumerate(range(a,b)):
        gr.text(j+0.5,y0+0.55,D[i],ha="center",va="center",fontsize=7,family="DejaVu Sans Mono",color="#222")
        gr.add_patch(Rectangle((j+0.04,y0-0.62),0.92,0.86,fc=FILL[C[i]],ec=EDGE if C[i] in("mm","gap") else FILL[C[i]],lw=0.4))
        gr.text(j+0.5,y0-0.19,P[i],ha="center",va="center",fontsize=7,family="DejaVu Sans Mono",color=TXT[C[i]])
        if i in fe_cols: gr.plot(j+0.5,y0+1.0,marker="v",ms=3.5,color=TEAL,mec="none")
    cs=[coord[i] for i in range(a,b) if coord[i]]
    gr.text(-0.2,y0+0.55,str(cs[0]),ha="right",va="center",fontsize=6,color="#555")
    gr.text(b-a+0.2,y0+0.55,str(cs[-1]),ha="left",va="center",fontsize=6,color="#555")
lx=0.0; ly=-4.3
for lab,key in [("identical","id"),("similar (BLOSUM62 > 0)","sim"),("mismatch","mm"),("gap","gap"),("premature stop","stop")]:
    gr.add_patch(Rectangle((lx,ly-0.25),0.8,0.5,fc=FILL[key],ec=EDGE if key in("mm","gap") else FILL[key],lw=0.4))
    gr.text(lx+1.1,ly,lab,va="center",fontsize=6,color="#333"); lx+=len(lab)*0.42+2.6
gr.plot(lx+0.5,ly,marker="v",ms=3.5,color=TEAL,mec="none"); gr.text(lx+1.1,ly,"Fe-binding H272, D274",va="center",fontsize=6,color="#333")
fig.text(0.38,0.835,"Control residues 239\u2013309 (top) aligned with the $\\mathit{P.\\,umblae}$ fragment (boxes): "
         f"{ident/n:.1%} identity, {sim/n:.0%} similarity over {n} positions",fontsize=7,color="#333",ha="left")
fig.suptitle("$\\it{Phyllodistomum}$ $\\it{umblae}$ (Gorgoderidae) retains a stop-disrupted fragment of the EGLN catalytic domain",
             x=0.02,y=0.985,ha="left",fontsize=8,fontweight="normal")
fig.text(0.005,0.90,"a",fontsize=10,fontweight="bold"); fig.text(0.365,0.90,"b",fontsize=10,fontweight="bold")
for ext in("png","svg","pdf"): fig.savefig(os.path.join(HERE,f"Figure3_EGLN_relic.{ext}"),dpi=300,bbox_inches="tight",facecolor="white")
print(f"identity {ident}/{n}, similarity {sim}/{n}, stops at control ~{stop_dpos}")
