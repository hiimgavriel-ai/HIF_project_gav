import pandas as pd, sys
FAMS=["HIFa","ARNT","CLOCK","BMAL","PER","SIM","AHR","NPAS","NPAS4"]
def calls(loci):
    out=[]
    for sp,g in loci.groupby("species"):
        st=g.status.iloc[0]; r=dict(species=sp)
        if "OK" not in str(st):
            for f in FAMS: r[f]="NA"; 
            r["status"]=st; out.append(r); continue
        for f in FAMS:
            x=g[(g.best_family==f)&(g.best_bits>=60)&((g.ratio.isna())|(g.ratio<=0.9))]
            cov={k:(x[k].fillna(0)>=0.5).any() for k in ["HLH","PASA","PASB"]}
            if f=="PER": full=cov["PASA"] and cov["PASB"]; part=cov["PASA"] or cov["PASB"]
            elif f=="NPAS4": full=cov["HLH"] and cov["PASA"]; part=cov["HLH"]   # NPAS4 query PAA75882 has 1 detectable PAS
            else: full=all(cov.values()); part=cov["HLH"] and (cov["PASA"] or cov["PASB"])
            r[f]="present" if full else ("tentative" if part else "absent")
            r[f+"_n"]=len(x); r[f+"_maxbits"]=x.best_bits.max() if len(x) else 0
        r["status"]=st; out.append(r)
    return pd.DataFrame(out)
if __name__=="__main__":
    loci=pd.concat([pd.read_csv(f) for f in sys.argv[2:]],ignore_index=True)
    c=calls(loci); c.to_csv(sys.argv[1],index=False)
    print(c[["species"]+FAMS].to_string(index=False))
