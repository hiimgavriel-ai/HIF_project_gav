#!/usr/bin/env python3
"""EGLN/VHL search of the 43 species first scored from protein sets, one container per genome on Modal.
Cleaned copy of the script that ran on 18 Dec 2026 (same commands and settings).
Setup: an image with blast, hmmer (with easel tools), mafft and curl; a Modal Volume holding flatworm_queries_27.txt.
Usage: modal run --detach search_43_genomes_modal.py   (results: /run43/<species>.json and .tbn.tsv on the Volume)"""
import modal
IMAGE = modal.Image.micromamba(python_version="3.12").micromamba_install(
    "blast", "hmmer", "easel", "mafft", "curl", channels=["conda-forge", "bioconda"])
vol = modal.Volume.from_name("hif-genomes", create_if_missing=True)
app = modal.App("hif-43-species")

@app.function(image=IMAGE, cpu=2.0, memory=8192, timeout=7200, retries=1, volumes={"/v": vol}, max_containers=43)
def search(name, acc):
    import os, re, subprocess, json, shutil
    shutil.rmtree("/tmp/w", ignore_errors=True); os.makedirs("/tmp/w"); os.chdir("/tmp/w")
    def run(c):
        r = subprocess.run(["bash", "-o", "pipefail", "-c", c], capture_output=True, text=True)
        if r.returncode: raise RuntimeError(c[:150] + " :: " + r.stderr[-400:])
        return r.stdout
    # 34 UniProt queries (trematode, other invertebrate/human, and three related enzymes as controls)
    G = {"EGLN_trem": "H2KRL3 A0A075ACC6 A0A4E0RDC5 A0A182ZZR0 A0A8T0D2F7 A0A8S9Z0K0 A0A4S2M271 A0ACE1DBA9 A0A8E0VKQ1",
         "EGLN_other": "Q9GZT9 Q96KS0 G5EBV0 Q7KTR6 V3ZSC5 R7TXX2 A0A1S3I943 A0A1S3JXY0",
         "VHL_trem": "G7YT08 A0A1S8WVQ0 A0A4E0R522 A0A8T0DPF5 A0A8S9YSH9 A0A4V3SDV3 A0ACE1DEN9",
         "VHL_other": "P40337 V3ZNG3 X1ZB33 Q9V3C1 A0A8W8KUX9 A0A1S3IFU2 A0A2T7NMT0",
         "ctrl": "P13674 Q8N543 Q96SZ5"}                      # P4HA1, OGFOD1, ADO
    seq = {}
    for g, a in G.items():
        for x in a.split():
            r = run(f"curl -sSfL --retry 6 https://rest.uniprot.org/uniprotkb/{x}.fasta")
            seq[f"{g}__{x}"] = "".join(r.split("\n")[1:])
    for i, l in enumerate(open("/v/flatworm_queries_27.txt")):  # proseriate, polyclad and extra trematode genes
        a, q = l.split(); seq[f"{a}__{i}"] = q.replace("*", "X")
    open("q.faa", "w").write("".join(f">{k}\n{v}\n" for k, v in seq.items()))
    H = {"EGLN_flat": ("EGLN_trem", "EGLN_pros"), "EGLN_other": ("EGLN_other",),
         "VHL_flat": ("VHL_trem", "VHL_pros", "VHL_poly"), "VHL_other": ("VHL_other",)}
    for h, p in H.items():
        open(h + ".faa", "w").write("".join(f">{k}\n{v}\n" for k, v in seq.items() if k.startswith(p)))
        run(f"mafft --localpair --maxiterate 1000 {h}.faa > {h}.aln && hmmbuild {h}.hmm {h}.aln")
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{acc[4:7]}/{acc[7:10]}/{acc[10:13]}/"
    d = re.findall(r'href="(' + re.escape(acc) + r'_[^"/]+)/"', run(f"curl -sSf --retry 5 {base}"))[0]
    run(f"curl -sSf --retry 5 -o g.fna.gz '{base}{d}/{d}_genomic.fna.gz' && gunzip -f g.fna.gz")
    # 400-kb pieces with 6-kb overlap for tblastn
    L, O = 400000, 6000
    with open("c.fna", "w") as o:
        def fl(n, q):
            q = "".join(q)
            if len(q) <= L: o.write(f">{n}\n{q}\n")
            else:
                for i in range(0, len(q), L - O): o.write(f">{n}:{i}\n{q[i:i+L]}\n")
        n = None; q = []
        for l in open("g.fna"):
            if l[0] == ">":
                if n: fl(n, q)
                n = l[1:].split()[0]; q = []
            else: q.append(l.strip())
        fl(n, q)
    run("makeblastdb -in c.fna -dbtype nucl -out db && rm c.fna")
    run("tblastn -query q.faa -db db -evalue 1 -seg yes -max_target_seqs 500 -max_hsps 20 -num_threads 4 "
        "-outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen sframe sseq' > tbn.tsv")
    # six-frame ORFs of 30+ residues; very long frames (repeat arrays) are cut at 5,000 residues for hmmsearch
    run("esl-translate -l 30 g.fna | awk '/^>/{split(substr($0,2),a,\" \");id=a[1];rest=substr($0,length(id)+2);"
        "print;n=0;k=0;next}{n+=length($0);print;if(n>=5000){k++;print \">\" id \"_part\" k rest;n=0}}' > orf.faa; rm g.fna")
    hm = {}
    for h in H:
        run(f"hmmsearch --cpu 4 -E 10 --domtblout {h}.dom -o /dev/null {h}.hmm orf.faa"); b = {}
        for x in (l.split() for l in open(h + ".dom") if l[0] != "#"):
            b.setdefault(x[0], (float(x[6]), x[0], int(x[15]), int(x[16]), " ".join(x[22:24])))
        hm[h] = sorted(b.values())[:6]
    os.makedirs("/v/run43", exist_ok=True)
    json.dump(dict(species=name, assembly=d, hmm=hm), open(f"/v/run43/{name}.json", "w")); shutil.copy("tbn.tsv", f"/v/run43/{name}.tbn.tsv")
    return name

@app.local_entrypoint()
def main():
    G = [l.split() for l in open("genomes_43.txt") if l.strip()]
    for n in search.starmap(G): print("done", n)
