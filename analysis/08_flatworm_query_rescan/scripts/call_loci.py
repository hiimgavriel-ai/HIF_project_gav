import pandas as pd, sys, os, glob, collections
OUT=sys.argv[1]
# query domain regions
dom=collections.defaultdict(list)
for l in open("q.dom"):
    if l.startswith("#"): continue
    f=l.split(); dom[f[3]].append((f[0],int(f[19]),int(f[20])))
REG={}
for q,ds in dom.items():
    r={}
    h=[d for d in ds if d[0]=="HLH"]
    if h: r["HLH"]=(h[0][1],h[0][2])
    pas=sorted([d for d in ds if d[0]!="HLH"],key=lambda x:x[1])
    if pas:
        a0=pas[0][1]; A=[d for d in pas if d[1]<a0+110]; B=[d for d in pas if d[1]>=a0+110]
        if B or q.startswith("PER__Hs")==False: r["PASA"]=(min(d[1] for d in A),max(d[2] for d in A))
        if B: r["PASB"]=(min(d[1] for d in B),max(d[2] for d in B))
        if not B and q.startswith("PER__Hs"): r["PASB"]=(min(d[1] for d in A),max(d[2] for d in A))
    REG[q]=r
cols="q s pid len qs qe ss se ev bits qlen sframe sseq".split()
rows=[]
for sp_dir in sorted(glob.glob(f"{OUT}/*/")):
    sp=os.path.basename(sp_dir.rstrip("/"))
    st=open(sp_dir+"status.txt").read().strip()
    f=sp_dir+"tbn.tsv"
    if not os.path.exists(f) or os.path.getsize(f)==0: rows.append(dict(species=sp,status=st)); continue
    t=pd.read_csv(f,sep="\t",header=None,names=cols)
    t["fam"]=t.q.str.split("__").str[0].replace({"BMALlike":"BMAL"})
    t["lo"]=t[["ss","se"]].min(axis=1); t["hi"]=t[["ss","se"]].max(axis=1); t["strand"]=(t.sframe>0).map({True:"+",False:"-"})
    # loci: per contig/strand merge within 30kb
    t=t.sort_values(["s","strand","lo"]); loc=[];cur=None;lid=-1
    for i,r in t.iterrows():
        if cur is None or r.s!=cur[0] or r.strand!=cur[1] or r.lo>cur[2]+30000:
            lid+=1; cur=[r.s,r.strand,r.hi]
        cur[2]=max(cur[2],r.hi); loc.append(lid)
    t["locus"]=loc
    for L,g in t.groupby("locus"):
        # per query: greedy non-overlapping (on query) HSP chain
        qsc={}
        for q,gq in g.groupby("q"):
            acc=[];sc=0
            for _,h in gq.sort_values("bits",ascending=False).iterrows():
                if all(min(h.qe,a[1])-max(h.qs,a[0])<20 for a in acc): acc.append((h.qs,h.qe)); sc+=h.bits
            qsc[q]=(sc,acc,gq.qlen.iloc[0])
        famsc={}
        for q,(sc,acc,ql) in qsc.items():
            fm=q.split("__")[0].replace("BMALlike","BMAL")
            if sc>famsc.get(fm,(0,))[0]: famsc[fm]=(sc,q,acc,ql)
        ranked=sorted(famsc.items(),key=lambda x:-x[1][0])
        best,(bsc,bq,bacc,bql)=ranked[0]
        ru=ranked[1] if len(ranked)>1 else (None,(0,None,None,None))
        cov=sum(b-a+1 for a,b in bacc)/bql
        dcov={}
        for k,(a,b) in REG.get(bq,{}).items():
            ov=sum(max(0,min(b,y)-max(a,x)+1) for x,y in bacc); dcov[k]=round(ov/(b-a+1),2)
        rows.append(dict(species=sp,status=st,contig=g.s.iloc[0],strand=g.strand.iloc[0],start=g.lo.min(),end=g.hi.max(),
            best_family=best,best_query=bq,best_bits=round(bsc,1),runner_up=ru[0],ratio=round(ru[1][0]/bsc,2) if bsc else None,
            query_cov=round(cov,2),HLH=dcov.get("HLH"),PASA=dcov.get("PASA"),PASB=dcov.get("PASB"),
            fam_scores=";".join(f"{k}:{v[0]:.0f}" for k,v in ranked[:5])))
df=pd.DataFrame(rows); df.to_csv("rescan_loci.csv",index=False)
print(df.groupby("species").status.first().to_string())
