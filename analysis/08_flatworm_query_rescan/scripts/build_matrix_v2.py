"""Build Fig 1 matrix v2 = v1 matrix + upgrade-only rescan calls (+ documented overrides).
Run from repo root:  python analysis/08_flatworm_query_rescan/scripts/build_matrix_v2.py"""
import pandas as pd
old=pd.read_csv("data/bhlhpas_presence_absence.csv")
U=pd.read_csv("analysis/08_flatworm_query_rescan/results/rescan_upgrades.csv")
F=["HIFa","ARNT","CLOCK","BMAL","PER","SIM","AHR","NPAS"]
new=old.copy().set_index("species"); basis={}
SKIP={("Minona_dolichovesicula","BMAL")}  # ambiguous fragment, tree support 19.3/20 -> not applied
for _,u in U.iterrows():
    if (u.species,u.family) in SKIP: continue
    new.loc[u.species,u.family]=u.rescan; basis[(u.species,u.family)]=f"rescan {u.old}->{u.rescan} ({u.max_bits:.0f} bits)"
# Macrostomum NPAS: bHLH+PAS-A gene model inside NPAS1/3 clade (98.9/98); PAS-B not detected -> tentative
for s in ["Macrostomum_lignano","Macrostomum_hystrix","Macrostomum_cliftonense","Macrostomum_karlingi"]:
    if new.loc[s,"NPAS"]=="absent": new.loc[s,"NPAS"]="tentative"; basis[(s,"NPAS")]="tree: NPAS1/3 clade 98.9/98, bHLH+PAS-A only"
o=old.set_index("species")
ch=[dict(species=s,family=f,old=o.loc[s,f],new=new.loc[s,f],basis=basis.get((s,f),"")) for s in new.index for f in F if new.loc[s,f]!=o.loc[s,f]]
order=["Macrostomorpha","Polycladida","Proseriata/other","Tricladida","Tricladida(land)","Monogenea","Trematoda","Cestoda"]
new=new.reset_index(); new["ci"]=new.clade.map({c:i for i,c in enumerate(order)}); new=new.sort_values("ci",kind="stable")
new[["species","clade","data_type"]+F].to_csv("data/bhlhpas_presence_absence_v2.csv",index=False)
pd.DataFrame(ch).sort_values(["species","family"]).to_csv("figures/figure1_bhlhpas/Fig1_v2_changed_cells.csv",index=False)
print(len(ch),"changed cells")
