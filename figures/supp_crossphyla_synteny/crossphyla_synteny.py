#!/usr/bin/env python3
"""
Supplementary - cross-phyla microsynteny of EGLN and VHL.
Gene order around EGLN/VHL is NOT conserved between three phyla that all retain
the genes (Opisthorchis viverrini / Lottia gigantea / Helobdella robusta): only
the focal gene is a reciprocal-best-hit ortholog across phyla; of 20 flanking
genes per locus, 11-15 have orthologs in another phylum but 0 are syntenic.
Hence absence of microsynteny in trematodes is the normal condition, not HGT.

Regenerates from bundled tables (no genome needed):
  neighborhoods.json, bh_<A>_<B>.tsv, nb_swissprot.tsv
Source genomes (RefSeq): O. viverrini GCF_000715545.1, L. gigantea GCF_000327385.1,
  H. robusta GCF_000326865.1.
Output: FigS_crossphyla_synteny.png / .svg
"""
import os, json, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch
HERE=os.path.dirname(os.path.abspath(__file__))
NB=json.load(open(os.path.join(HERE,"neighborhoods.json")))
sps=["trematode","mollusc","annelid"]
disp={"trematode":("O. viverrini","Trematoda"),"mollusc":("L. gigantea","Mollusca"),"annelid":("H. robusta","Annelida")}
def shortname(s):
    m=re.search(r"Short=([^;\[]+)",s)
    if m: return m.group(1).strip()[:12]
    m=re.search(r"Full=([^;\[]+)",s)
    if m:
        w=m.group(1).strip(); return w[:14] if len(w)<=14 else w[:13]+"\u2026"
    return "?"
lab={}
for ln in open(os.path.join(HERE,"nb_swissprot.tsv")):
    f=ln.rstrip("\n").split("\t")
    if len(f)>=2: lab[f[0]]=shortname(f[1])
bh={}
for A in sps:
    for B in sps:
        if A==B: continue
        bh[(A,B)]={}
        p=os.path.join(HERE,f"bh_{A}_{B}.tsv")
        if os.path.exists(p):
            for l in open(p):
                ff=l.split(); bh[(A,B)][ff[2]]=float(ff[4])
has_o=lambda sp,pid: any(bh[(sp,B)].get(pid,0)>50 for B in sps if B!=sp)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none"})
EGLN_C="#e07b20"; VHL_C="#1b8a7a"; GREY="#9e9e9e"; LGREY="#dcdcdc"
fig,axes=plt.subplots(2,1,figsize=(13,9.4))
def arrow(ax,x,y,st,color,w=0.74,h=0.30):
    hd=0.3*w
    if st=="+": ax.add_patch(FancyArrow(x-w/2,y,w,0,width=h,head_width=h*1.7,head_length=hd,length_includes_head=True,color=color,lw=0,zorder=3))
    else: ax.add_patch(FancyArrow(x+w/2,y,-w,0,width=h,head_width=h*1.7,head_length=hd,length_includes_head=True,color=color,lw=0,zorder=3))
def panel(ax,locus,foccol,title):
    yof={sp:(len(sps)-1-i)*1.6 for i,sp in enumerate(sps)}
    ax.axvspan(-0.5,0.5,color=foccol,alpha=0.09,zorder=0)
    for sp in sps:
        y=yof[sp]; rows=NB[sp][locus]; xs=[r[0] for r in rows]
        ax.plot([min(xs)-0.5,max(xs)+0.5],[y,y],color="#555",lw=1.0,zorder=1)
        for off,g,pid,stn,pr in rows:
            foc=(off==0); col=foccol if foc else (GREY if (pid and has_o(sp,pid)) else LGREY)
            arrow(ax,off,y,stn,col)
            name="EGLN" if (foc and locus=="EGLN") else ("VHL" if foc else lab.get(pid,"hyp."))
            ax.text(off,y+0.34,name,ha="center",va="bottom",fontsize=5.4,rotation=32,
                    color=(foccol if foc else "#444"),fontweight=("bold" if foc else "normal"))
        ax.text(-6.6,y+0.05,disp[sp][0],ha="right",va="center",fontstyle="italic",fontsize=9)
        ax.text(-6.6,y-0.34,disp[sp][1],ha="right",va="center",fontsize=6.4,color="#777")
    ax.text(0,max(yof.values())+1.0,locus,ha="center",va="bottom",fontsize=12,fontweight="bold",color=foccol)
    ax.set_xlim(-9.2,6.3); ax.set_ylim(-0.8,max(yof.values())+1.5); ax.axis("off")
    ax.set_title(title,loc="left",fontsize=10.5,x=0.0)
panel(axes[0],"EGLN",EGLN_C,"a   EGLN neighbourhood (\u00b15 genes)")
panel(axes[1],"VHL",VHL_C,"b   VHL neighbourhood (\u00b15 genes)")
leg=[Patch(fc=EGLN_C,label="focal EGLN"),Patch(fc=VHL_C,label="focal VHL"),
     Patch(fc=GREY,label="flanking gene \u2014 ortholog present in another phylum (but not syntenic)"),
     Patch(fc=LGREY,label="flanking gene \u2014 no confident ortholog")]
fig.legend(handles=leg,loc="lower center",ncol=2,frameon=False,fontsize=8,bbox_to_anchor=(0.5,0.055))
fig.suptitle("Microsynteny of EGLN and VHL is not conserved across phyla \u2014 only the gene itself is shared",
             x=0.015,ha="left",fontsize=13,fontweight="bold",y=0.99)
fig.text(0.015,0.015,"Three phyla that all retain EGLN/VHL. Of 20 flanking genes per locus, 11\u201315 have orthologs in each other phylum "
         "but 0 are syntenic \u2014 gene order is scrambled in every lineage. Gene labels: best SwissProt match (blastp, E<1e-5).",
         fontsize=6.8,color="#555")
fig.subplots_adjust(left=0.01,right=0.99,top=0.93,bottom=0.12,hspace=0.30)
for e in ("png","svg"): fig.savefig(os.path.join(HERE,f"FigS_crossphyla_synteny.{e}"),dpi=220,bbox_inches="tight",facecolor="white")
if __name__=="__main__": pass
