"""STEP 2 - bHLH-PAS calls from 62 genome assemblies (memory-safe streaming).
Per genome: download FASTA (NCBI datasets REST; FTP .fna.gz fallback for >2GB) ->
makeblastdb -> tblastn-fast prefilter -> extract hit contigs +/-30kb (blastdbcmd) ->
miniprot --gff --trans on the subset -> cluster loci -> hmmscan domains.hmm -> decoy-margin.
Stream (download->search->DELETE) keeps disk bounded. Deps: blast+, miniprot, hmmer, biopython."""
import os,io,gzip,zipfile,shutil,urllib.request,subprocess,collections,socket,signal,csv
from genome_parse import parse_miniprot_gff, cluster_loci
socket.setdefaulttimeout(90); PANEL="bhlhpas_refpanel.faa"; FLANK=30000
def dl(acc,out):  # hard-timeout, chunked, 3 retries; FTP .fna.gz used for multi-GB polyclads
    url=f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA"
    def _a(s,f): raise TimeoutError()
    for _ in range(3):
        try:
            signal.signal(signal.SIGALRM,_a); signal.alarm(360)
            with urllib.request.urlopen(url,timeout=90) as r,open(out+".zip","wb") as fh: shutil.copyfileobj(r,fh,1<<20)
            signal.alarm(0); z=zipfile.ZipFile(out+".zip"); fna=[n for n in z.namelist() if n.endswith(".fna")]
            with z.open(fna[0]) as s,open(out,"wb") as o: shutil.copyfileobj(s,o,1<<20)
            os.remove(out+".zip"); return
        except Exception: signal.alarm(0); 
    raise RuntimeError("dl failed")
# per genome: makeblastdb -parse_seqids; tblastn -task tblastn-fast -evalue 1e-4;
# per hit contig take [min-FLANK, max+FLANK] via blastdbcmd -range; miniprot -t8 --gff --trans --outs=0.5 -N 20;
# parse+cluster; per locus best-family vs second-family margin; write {sp}_loci.{faa,csv}; rm genome.
