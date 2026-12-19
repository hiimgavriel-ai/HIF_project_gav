
import os,sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor
W=sys.argv[1]; os.chdir(W); os.makedirs("out",exist_ok=True)
def chunk(a,b,L=400000,O=6000):
    with open(b,"w") as o:
        def fl(n,q):
            q="".join(q)
            if len(q)<=L: o.write(f">{n}\n{q}\n"); return
            for i in range(0,len(q),L-O): o.write(f">{n}:{i}\n{q[i:i+L]}\n")
        n=None;q=[]
        for l in open(a):
            if l[0]==">":
                if n: fl(n,q)
                n=l[1:].split()[0];q=[]
            else: q.append(l.strip())
        fl(n,q)
def one(x,th):
    name,acc,asm,mb=x
    if os.path.exists(f"out/{name}.done"): return
    t="tmp_"+name; subprocess.run(f"rm -rf {t}; mkdir {t}",shell=True); t0=time.time()
    run=lambda c: subprocess.run(c,shell=True,check=True,stderr=open(f"out/{name}.err","a"),timeout=5400)
    u=f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{acc[4:7]}/{acc[7:10]}/{acc[10:13]}/{acc}_{asm}/{acc}_{asm}_genomic.fna.gz"
    fm="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen sframe sseq"
    try:
        run(f"curl -sS -f --retry 4 -o {t}/g.fna.gz '{u}' && gunzip -f {t}/g.fna.gz")
        chunk(f"{t}/g.fna",f"{t}/c.fna"); run(f"makeblastdb -in {t}/c.fna -dbtype nucl -out {t}/db > /dev/null")
        st=subprocess.run(f"esl-seqstat --dna {t}/g.fna | grep -E 'Number|Total' | awk '{{print $NF}}'",shell=True,capture_output=True,text=True).stdout.split()
        run(f"tblastn -query queries.faa -db {t}/db -evalue 1 -seg yes -max_target_seqs 500 -max_hsps 20 -num_threads {th} -outfmt '{fm}' > out/{name}.tbn.tsv")
        run(f"tblastn -query markers.faa -db {t}/db -evalue 1e-8 -seg yes -max_target_seqs 6 -max_hsps 6 -num_threads {th} -outfmt '{fm}' > out/{name}.mk.tsv")
        ids=sorted({l.split("\t")[1] for l in open(f"out/{name}.tbn.tsv") if not l.startswith("ctrl") and float(l.split("\t")[8])<1e-4})
        if ids:
            open(f"{t}/hid","w").write("\n".join(ids[:300])+"\n"); run(f"esl-sfetch --index {t}/c.fna > /dev/null; esl-sfetch -f {t}/c.fna {t}/hid > out/{name}.hit.fna")
        os.remove(f"{t}/c.fna")
        run(f"esl-translate -l 30 {t}/g.fna > {t}/orf.faa; rm {t}/g.fna")
        for h in ("eg_flat","vhl_flat","eg_nonf","vhl_nonf"):
            run(f"hmmsearch --cpu {th} -E 10 --domE 10 --domtblout out/{name}.{h}.dom -o /dev/null {h}.hmm {t}/orf.faa")
            run(f"grep -v '^#' out/{name}.{h}.dom | awk '{{print $1}}' | sort -u > {t}/ids; if [ -s {t}/ids ]; then awk 'NR==FNR{{a[$1]=1;next}} /^>/{{split(substr($1,2),b,\" \");p=(b[1] in a)}} p' {t}/ids {t}/orf.faa > out/{name}.{h}.faa; fi")
        open(f"out/{name}.done","w").write(f"{name}\t{acc}\t{st[0]}\t{st[1]}\t{time.time()-t0:.0f}s\n"); print(open(f"out/{name}.done").read().strip(),flush=True)
    except Exception as e: print("FAIL",name,str(e)[:300],flush=True)
    subprocess.run(f"rm -rf {t}",shell=True)
G=[l.split() for l in open("all.txt") if l.strip()]
with ThreadPoolExecutor(2) as ex: list(ex.map(lambda x:one(x,1),[x for x in G if float(x[3])<1000]))
for x in G:
    if float(x[3])>=1000: one(x,2)
print("ALL", len([f for f in os.listdir("out") if f.endswith(".done")]),flush=True)
