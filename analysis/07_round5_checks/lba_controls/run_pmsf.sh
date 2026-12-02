set -u; mkdir -p out; export PATH=/opt/conda/bin:$PATH; iqtree --version | head -1
# PMSF: site frequencies from LG+C20+F+G on the ML guide tree, then full search with UFBoot/SH-aLRT
iqtree -s p3_0.5.faa -m LG+C20+F+G -te egln_176.treefile -pre out/guide_c20 -nt 8 -seed 1 -quiet > out/guide.stdout 2>&1
iqtree -s p3_0.5.faa -m LG+C20+F+G -ft egln_176.treefile -B 1000 -alrt 1000 -pre out/pmsf_c20 -nt 8 -seed 1 -quiet > out/pmsf.stdout 2>&1
ls out
