import dendropy, pandas as pd, sys
m=pd.read_csv(sys.argv[2]).set_index("tag")
t=dendropy.Tree.get(path=sys.argv[1],schema="newick",preserve_underscores=True)
tips={l.taxon.label for l in t.leaf_node_iter()}; g=lambda x:m.loc[x,"group"]; sp=lambda x:m.loc[x,"superphylum"]
T={x for x in tips if g(x)=="Platyhelminthes"}; N={x for x in tips if g(x) in("Chromadorea","Enoplea")}
Ch={x for x in tips if g(x)=="Chromadorea"}; L={x for x in tips if sp(x)=="Lophotrochozoa"}
def sup(S):
    for nd in t.postorder_internal_node_iter():
        ls={l.taxon.label for l in nd.leaf_iter()}
        if ls==S or tips-ls==S: return nd.label or "(present, no label)"
    return "not monophyletic"
for name,S in [("Trematoda",T),("Trematoda+Nematoda",T|N),("Nematoda",N),("Trematoda+Chromadorea",T|Ch),("Lophotrochozoa",L)]:
    if S: print(f"{name:24s} {sup(S)}")
# sister of trematode clade: smallest clade containing T plus something
para=[x for x in tips if g(x)=="paralog"]
t.reroot_at_edge(t.mrca(taxa=[t.taxon_namespace.get_taxon(p) for p in para]).edge,update_bipartitions=True) if para else None
mr=t.mrca(taxa=[t.taxon_namespace.get_taxon(x) for x in T]); par=mr.parent_node
sis=[l.taxon.label for c in par.child_nodes() if c is not mr for l in c.leaf_iter()]
from collections import Counter
print("sister of Trematoda:",dict(Counter(g(x) for x in sis)),"support",par.label)
