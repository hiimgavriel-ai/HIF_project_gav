import re, collections
def parse_miniprot_gff(path):
    """Parse miniprot --gff --trans output into alignment records."""
    recs=[]; cur=None
    for line in open(path):
        if line.startswith("##PAF"):
            p=line.rstrip("\n").split("\t"); tags={}
            for f in p[12:]:
                if ":" in f: tags[f.split(":")[0]]=f.split(":")[-1]
            cur=dict(query=p[1],family=p[1].split("__")[0],contig=p[6],strand=p[5],
                     score=int(tags.get("ms",tags.get("AS","0"))),prot=None,start=None,end=None)
        elif line.startswith("##STA") and cur is not None:
            cur["prot"]=line.rstrip("\n").split("\t")[1].replace("*","")
        elif not line.startswith("#"):
            f=line.rstrip("\n").split("\t")
            if len(f)>=9 and f[2]=="mRNA" and cur is not None:
                cur["start"]=int(f[3]); cur["end"]=int(f[4]); recs.append(cur); cur=None
    return recs
def cluster_loci(recs):
    """Collapse overlapping mRNA alignments (same contig+strand) into loci."""
    byc=collections.defaultdict(list)
    for r in recs:
        if r["start"] is not None: byc[(r["contig"],r["strand"])].append(r)
    loci=[]
    for rs in byc.values():
        rs.sort(key=lambda x:x["start"]); cluster=[]; end=None
        for r in rs:
            if end is None or r["start"]<=end: cluster.append(r); end=max(end or r["end"],r["end"])
            else: loci.append(cluster); cluster=[r]; end=r["end"]
        if cluster: loci.append(cluster)
    return loci
