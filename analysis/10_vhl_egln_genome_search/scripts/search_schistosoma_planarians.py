
import os,sys,subprocess,time,urllib.request,re
W=sys.argv[1]; os.chdir(W); os.makedirs("out",exist_ok=True); os.makedirs("tmp",exist_ok=True)
run=lambda c: subprocess.run(c,shell=True,check=True,stderr=open("err.log","a"))
for f in ("eg_flat","vhl_flat"):
    if not os.path.exists(f+".hmm"):
        run(f"mafft --quiet --localpair --maxiterate 500 {f}.faa > {f}.aln; hmmbuild --amino --symfrac 0.4 {f}.hmm {f}.aln > /dev/null")
run("cp ../egln/nonf.hmm eg_nonf.hmm; cp ../vhl2/nonf.hmm vhl_nonf.hmm")
G=[l.split() for l in open(sys.argv[2]) if l.strip()]
for name,acc,asm in G:
    if os.path.exists(f"out/{name}.done"): continue
    t0=time.time(); d=acc[4:7]+"/"+acc[7:10]+"/"+acc[10:13]
    u=f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{d}/{acc}_{asm}/{acc}_{asm}_genomic.fna.gz"
    try:
        run(f"curl -sS -f --retry 4 -o tmp/g.fna.gz '{u}' && gunzip -f tmp/g.fna.gz")
        run("makeblastdb -in tmp/g.fna -dbtype nucl -out tmp/db > /dev/null")
        st=subprocess.run("esl-seqstat --dna tmp/g.fna | grep -E 'Number|Total'",shell=True,capture_output=True,text=True).stdout.replace("\n"," ")
        run(f"tblastn -query queries.faa -db tmp/db -evalue 10 -seg yes -max_target_seqs 500 -num_threads 2 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen sframe sseq' > out/{name}.tbn.tsv")
        t1=time.time()
        run("esl-translate -l 30 tmp/g.fna > tmp/orf.faa")
        for h in ("eg_flat","vhl_flat","eg_nonf","vhl_nonf"):
            run(f"hmmsearch --cpu 2 -E 10 --domE 10 -A tmp/{h}.sto --domtblout out/{name}.{h}.dom {h}.hmm tmp/orf.faa > tmp/{h}.txt")
            run(f"grep -v '^#' out/{name}.{h}.dom | awk '{{print $1}}' | sort -u > tmp/ids; if [ -s tmp/ids ]; then awk 'NR==FNR{{a[$1]=1;next}} /^>/{{split(substr($1,2),b,\" \");p=(b[1] in a)}} p' tmp/ids tmp/orf.faa > out/{name}.{h}.faa; fi")
        open(f"out/{name}.done","w").write(f"{name} {acc} {st} tbn {t1-t0:.0f}s total {time.time()-t0:.0f}s")
        print(open(f"out/{name}.done").read(),flush=True)
    except Exception as e:
        print("FAIL",name,u,e,flush=True)
    subprocess.run("rm -rf tmp/*",shell=True)
