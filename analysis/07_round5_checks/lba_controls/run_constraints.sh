set -u; mkdir -p out; export PATH=/opt/conda/bin:$PATH; iqtree --version | head -1
M="Q.INSECT+R7"
for k in gast moll lopho; do iqtree -s p3_0.5.faa -m $M -g k_$k.tre -pre out/c_$k -nt 2 -seed 1 -quiet > out/c_$k.stdout 2>&1 & done
iqtree -s p3_nonem.faa -m $M -B 1000 -alrt 1000 -pre out/nonem -nt 2 -seed 1 -quiet > out/nonem.stdout 2>&1 &
iqtree -s p3_nonem.faa -m $M -g k_lopho_nonem.tre -pre out/nonem_c_lopho -nt 2 -seed 1 -quiet > out/nonem_c_lopho.stdout 2>&1 &
wait
ls out
