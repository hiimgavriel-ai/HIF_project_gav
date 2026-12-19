
import os,re,glob,subprocess,collections,pandas as pd,numpy as np
C=os.environ["CS_WORKDIR"]+"/.cache/"; W4=C+"smeg4/"
E=os.path.dirname(__import__("shutil").which("blastp"))   # folder of the BLAST+ programs
cols="q s pid len qs qe ss se ev bits qlen frame sseq".split()
hdesc={}
for l in open(C+"smeg/ref.faa"):
    if l[0]==">": a=l[1:].strip().split(" ",1); hdesc[a[0]]=a[1] if len(a)>1 else a[0]
def load(n,kind="tbn",d=None):
    for d in ([d] if d else ["smeg4","smeg3","smeg2","smeg"]):
        f=f"{C}{d}/out/{n}.{kind}.tsv"
        if os.path.exists(f) and os.path.getsize(f): break
    else: return pd.DataFrame(columns=cols+["g","lo","hi"])
    x=pd.read_csv(f,sep="\t",names=cols); x["g"]=x.q.str.split("__").str[0]; x["lo"]=x[["ss","se"]].min(axis=1); x["hi"]=x[["ss","se"]].max(axis=1); return x
def blastp(seqs,db=C+"smeg/ref",ev=10,mt=60,ws=3):
    if not seqs: return {}
    f=C+"smeg4/t.faa"; open(f,"w").write("".join(f">{k}\n{s}\n" for k,s in seqs.items()))
    o=subprocess.run(f"{E}/blastp -query {f} -db {db} -evalue {ev} -seg no -word_size {ws} -num_threads 1 -max_target_seqs {mt} -outfmt '6 qseqid sseqid pident length evalue bitscore'",shell=True,capture_output=True,text=True).stdout
    r={}
    for l in o.split("\n"):
        if l: a=l.split("\t"); r.setdefault(a[0],[]).append((a[1],float(a[2]),int(a[3]),float(a[4]),float(a[5])))
    return r
def loci(n,gene,emax=1,gap=3000):
    sp=n
    d=load(n); d=d[d.g.str.startswith(gene+"_")&(d.ev<=emax)].sort_values(["s","lo"]); d=d.assign(own=[sp in q for q in d.q]); out=[]
    for s,x in d.groupby("s"):
        cur=[];hi=None
        for r in x.itertuples():
            if cur and r.lo>hi+gap: out.append(cur);cur=[];hi=None
            cur.append(r); hi=r.hi if hi is None else max(hi,r.hi)
        out.append(cur)
    res=[]
    for c in out:
        c=pd.DataFrame(c); b=c.sort_values("bits",ascending=False).iloc[0]; ns=c[~c["own"]].sort_values("bits",ascending=False)
        res.append(dict(contig=b.s,lo=c.lo.min(),hi=c.hi.max(),bits=b.bits,ev=b.ev,q=b.q,aln=f"{b.qs}-{b.qe}/{b.qlen}",nq=c.q.nunique(),nonself_bits=ns.bits.iloc[0] if len(ns) else 0,nonself_ev=ns.ev.iloc[0] if len(ns) else 9,nonself_q=ns.q.iloc[0] if len(ns) else "",seq=b.sseq.replace("-","").replace("*","X")))
    return pd.DataFrame(res).sort_values("bits",ascending=False).reset_index(drop=True) if res else pd.DataFrame()
def annot(r):
    if not len(r): return r
    ids=blastp({str(i):s for i,s in r.seq.items()}); r["human_etc"]=None; r["hE"]=9.; r["hpid"]=0.
    for i in r.index:
        h=[x for x in ids.get(str(i),[]) if not x[0].startswith(("EGLN_","VHL_")) or "__" in x[0] and x[0].split("__")[0] in("EGLN","VHL")]
        if h: r.loc[i,"human_etc"]=(h[0][0] if h[0][0].startswith(("EGLN","VHL","P4H","ADO")) else hdesc.get(h[0][0],h[0][0]))[:60]; r.loc[i,"hE"]=h[0][3]; r.loc[i,"hpid"]=h[0][1]
    return r
def comp(n):
    m=load(n,"mk","smeg4"); return m.q.nunique()
def ctrl(n):
    d=load(n); return {g[4:]:float(x.bits.max()) for g,x in d[d.g.str.startswith("ctrl")].groupby("g")}
