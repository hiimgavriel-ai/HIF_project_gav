#!/usr/bin/env python3
"""B9 - screen Syndermata genomes for HIFa, EGLN, VHL (+ ARNT positive control).
tBLASTn (E<1e-5) of 14 queries -> each HSP translated subject segment BLASTP'd against reviewed human
proteome -> HSPs grouped into loci (same contig/strand within 20 kb) -> locus family = best human hit.
Family present if >=1 locus whose best human hit is in that family."""
import sys, subprocess, os, collections, pandas as pd
FAM={"HIF1A":"HIFa","EPAS1":"HIFa","HIF3A":"HIFa","EGLN1":"EGLN","EGLN2":"EGLN","EGLN3":"EGLN","VHL":"VHL","VHLL":"VHL","ARNT":"ARNT","ARNT2":"ARNT"}
QF={"HIF1_CAEEL":"HIFa","HIF1A_HUMAN":"HIFa","SIMA_DROME":"HIFa","EPAS1_HUMAN":"HIFa","HIF3A_HUMAN":"HIFa","EGL9_CAEEL":"EGLN","EGLN2_HUMAN":"EGLN",
    "EGLN1_HUMAN":"EGLN","EGLN3_HUMAN":"EGLN","Q8SX21_DROME":"EGLN","VHL_HUMAN":"VHL","VHL_DROME":"VHL","VHL_CAEEL":"VHL","ARNT_HUMAN":"ARNT"}
sp,thr=sys.argv[1],sys.argv[2] if len(sys.argv)>2 else "2"
g=f"g/{sp}.fna"; db=f"g/{sp}"
if not os.path.exists(db+".nsq") and not os.path.exists(db+".00.nsq") and not os.path.exists(db+".nal"):
    subprocess.run(["makeblastdb","-in",g,"-dbtype","nucl","-out",db,"-max_file_sz","4GB"],capture_output=True)
out=subprocess.run(["tblastn","-query","q_screen.faa","-db",db,"-evalue","1e-5","-num_threads",thr,"-max_target_seqs","50",
   "-outfmt","6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sseq"],capture_output=True,text=True).stdout
rows=[l.split("\t") for l in out.splitlines()]
H=pd.DataFrame(rows,columns="q s pid len qs qe ss se e bits sseq".split())
if len(H)==0:
    pd.DataFrame([dict(species=sp,family=f,n_hsp=0,n_loci_family=0,best_E=None,best_human=None) for f in ["HIFa","EGLN","VHL","ARNT"]]).to_csv(f"res/{sp}.csv",index=False); sys.exit()
for c in ["pid","len","qs","qe","ss","se","bits"]: H[c]=H[c].astype(float)
H["e"]=H.e.astype(float); H["qn"]=H.q.str.split("|").str[2]; H["qfam"]=H.qn.map(QF)
H["lo"]=H[["ss","se"]].min(axis=1); H["hi"]=H[["ss","se"]].max(axis=1); H["strand"]=(H.se>H.ss).map({True:"+",False:"-"})
# reciprocal: unique sseq segments
H["seg"]=H.sseq.str.replace("-","").str.replace("*","X")
u=H.drop_duplicates("seg").reset_index(drop=True); u["sid"]=["s%d"%i for i in range(len(u))]
with open(f"tmp_{sp}.faa","w") as f:
    for _,r in u.iterrows():
        if len(r.seg)>=25: f.write(f">{r.sid}\n{r.seg}\n")
rb=subprocess.run(["blastp","-query",f"tmp_{sp}.faa","-db","human_sp","-evalue","1e-3","-max_target_seqs","5","-num_threads",thr,
   "-outfmt","6 qseqid sseqid evalue bitscore"],capture_output=True,text=True).stdout
best={}
for l in rb.splitlines():
    q,s,e,b=l.split("\t"); b=float(b); gname=s.split("|")[2].split("_")[0]
    if b>best.get(q,("",0))[1]: best[q]=(gname,b)
seg2=dict(zip(u.seg,u.sid)); H["sid"]=H.seg.map(seg2); H["rhit"]=H.sid.map(lambda x: best.get(x,("none",0))[0]); H["rbits"]=H.sid.map(lambda x: best.get(x,("none",0))[1])
H["rfam"]=H.rhit.map(lambda x: FAM.get(x,"other"))
# loci
H=H.sort_values(["s","strand","lo"]); loc=[]; cur=None; k=-1
for _,r in H.iterrows():
    key=(r.s,r.strand)
    if cur is None or key!=cur[0] or r.lo>cur[1]+20000: k+=1; cur=[key,r.hi]
    else: cur[1]=max(cur[1],r.hi)
    loc.append(k)
H["locus"]=loc
L=H.sort_values("rbits",ascending=False).groupby("locus").first().reset_index()
res=[]
for f in ["HIFa","EGLN","VHL","ARNT"]:
    qh=H[H.qfam==f]; lf=L[L.rfam==f]
    hitl=H[(H.qfam==f)].sort_values("e")
    top=hitl.iloc[0] if len(hitl) else None
    res.append(dict(species=sp,family=f,n_hsp=len(qh),n_loci_family=len(lf),
        best_E=(lf.e.min() if len(lf) else (top.e if top is not None else None)),
        best_human=(";".join(sorted(set(lf.rhit))) if len(lf) else (f"top query-hit locus -> {top.rhit}" if top is not None else None)),
        loci=";".join(f"{r.s}:{int(r.lo)}-{int(r.hi)}" for _,r in lf.iterrows())[:300]))
os.makedirs("res",exist_ok=True); pd.DataFrame(res).to_csv(f"res/{sp}.csv",index=False); H.drop(columns=["sseq","seg"]).to_csv(f"res/{sp}.hsps.tsv",sep="\t",index=False)
os.remove(f"tmp_{sp}.faa"); print(sp, {r["family"]:r["n_loci_family"] for r in res})
