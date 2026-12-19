
import os,sys,subprocess,time
W=sys.argv[1]; os.chdir(W)
G=[l.split() for l in open("all.txt") if l.strip()]
for name,acc,asm,mb in G:
    if os.path.exists(f"out/{name}.done"): continue
    t="tmq_"+name; subprocess.run(f"rm -rf {t}; mkdir {t}",shell=True); t0=time.time()
    run=lambda c: subprocess.run(c,shell=True,check=True,stderr=open(f"out/{name}.err2","a"))
    u=f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{acc[4:7]}/{acc[7:10]}/{acc[10:13]}/{acc}_{asm}/{acc}_{asm}_genomic.fna.gz"
    try:
        assert os.path.exists(f"out/{name}.tbn.tsv") and os.path.exists(f"out/{name}.mk.tsv"), "no tblastn result"
        run(f"curl -sS -f --retry 4 -o {t}/g.fna.gz '{u}' && gunzip -f {t}/g.fna.gz")
        st=subprocess.run(f"esl-seqstat --dna {t}/g.fna | grep -E 'Number|Total' | awk '{{print $NF}}'",shell=True,capture_output=True,text=True).stdout.split()
        # very long frames (repeat arrays) are cut into 5,000-residue records so that hmmsearch accepts them
        run("esl-translate -l 30 "+t+"/g.fna | awk '/^>/{split(substr($0,2),a,\" \");id=a[1];rest=substr($0,length(id)+2);print;n=0;k=0;next}{n+=length($0);print;if(n>=5000){k++;print \">\" id \"_part\" k rest;n=0}}' > "+t+"/orf.faa; rm "+t+"/g.fna")
        for h in ("eg_flat","vhl_flat","eg_nonf","vhl_nonf"):
            run(f"hmmsearch --cpu 2 -E 10 --domE 10 --domtblout out/{name}.{h}.dom -o /dev/null {h}.hmm {t}/orf.faa")
            run(f"grep -v '^#' out/{name}.{h}.dom | awk '{{print $1}}' | sort -u > {t}/ids; if [ -s {t}/ids ]; then awk 'NR==FNR{{a[$1]=1;next}} /^>/{{split(substr($1,2),b,\" \");p=(b[1] in a)}} p' {t}/ids {t}/orf.faa > out/{name}.{h}.faa; fi")
        open(f"out/{name}.done","w").write(f"{name}\t{acc}\t{st[0]}\t{st[1]}\t{time.time()-t0:.0f}s\n"); print("ok",name,flush=True)
    except Exception as e: print("FAIL",name,str(e)[:300],flush=True)
    subprocess.run(f"rm -rf {t}",shell=True)
