#!/usr/bin/env python3
"""EGLN origin tests with all 196 proteins (and 174 without fast-evolving lineages) on Modal.
Cleaned copy of the scripts that ran on 18 Dec 2026 (IQ-TREE 3.1.4, same commands and seeds).
Put egln196.aln, egln174_nofast.aln and egln196_constraints/ on the Volume under /egln196 first.
Usage: modal run --detach run_egln196_modal.py::searches   then   modal run --detach run_egln196_modal.py::tests"""
import modal
IMAGE = modal.Image.micromamba(python_version="3.12").micromamba_install("iqtree=3.1.4", channels=["conda-forge", "bioconda"])
vol = modal.Volume.from_name("hif-genomes", create_if_missing=True); app = modal.App("egln196")
FULL = ["ml", "vert_loose", "vert_type1_lopho", "oldHGT_gastropod", "oldHGT_mollusc", "hostHGT_type1_gastropod",
        "hostHGT_type2_gastropod", "all_flatworm_EGLN_one_gene", "trematodes_from_copyB", "trem_copyA_in_type2"]
NOFAST = ["ml", "vert_type1_lopho", "oldHGT_gastropod", "hostHGT_type1_gastropod", "hostHGT_type2_gastropod"]

@app.function(image=IMAGE, cpu=2.0, memory=1536, timeout=9000, volumes={"/v": vol})
def search(prefix, aln, name, seed, support):
    import subprocess, os
    os.makedirs("/v/egln196/out", exist_ok=True)
    x = ("-B 1000 -alrt 1000" if support else "") if name == "ml" else f"-g /v/egln196/{'nofast' if prefix else 'egln196'}_constraints/{name}.tre"
    subprocess.run(f"iqtree -s /v/egln196/{aln} -m Q.INSECT+R7 {x} -T 2 -seed {seed} -pre /v/egln196/out/{prefix}{name}_s{seed} --quiet -redo", shell=True, check=True)

@app.function(image=IMAGE, cpu=4.0, memory=6144, timeout=7200, volumes={"/v": vol})
def au(tag, aln, model, names, prefix):
    """AU test on the best tree found for each scenario (highest likelihood over the starts)."""
    import subprocess, os, re, glob
    os.chdir("/tmp"); best = {}
    for h in names:
        best[h] = max((float(re.search(r"Log-likelihood of the tree: (\S+)", open(f).read()).group(1)), f[:-7])
                      for f in glob.glob(f"/v/egln196/out/{prefix}{h}_s?.iqtree"))[1]
    open("set.nwk", "w").write("".join(open(best[h] + ".treefile").read().strip() + "\n" for h in names))
    subprocess.run(f"iqtree -s /v/egln196/{aln} -m {model} -z set.nwk -n 0 -zb 100000 -au -te {best['ml']}.treefile "
                   f"-T 4 -seed 1 -pre /v/egln196/out/{tag} --quiet -redo", shell=True, check=True)

@app.local_entrypoint()
def searches():
    jobs = [("", "egln196.aln", h, s, True) for h in FULL for s in (1, 2)] + [("NF_", "egln174_nofast.aln", h, 1, False) for h in NOFAST]
    list(search.starmap(jobs))

@app.local_entrypoint()
def tests():
    list(au.starmap([("AU_196_Q.INSECT", "egln196.aln", "Q.INSECT+R7", FULL, ""), ("AU_196_C20", "egln196.aln", "LG+C20+F+G", FULL, ""),
                     ("AU_196_C60", "egln196.aln", "LG+C60+F+G", FULL, ""), ("AU_174_Q.INSECT", "egln174_nofast.aln", "Q.INSECT+R7", NOFAST, "NF_"),
                     ("AU_174_C20", "egln174_nofast.aln", "LG+C20+F+G", NOFAST, "NF_")]))
