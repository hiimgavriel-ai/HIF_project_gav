#!/usr/bin/env python3
"""
Figure 3 - Microsynteny of the VHL and EGLN loci across Trematoda.

Four trematodes that retain VHL (Clonorchis, Opisthorchis, Fasciola, Cardicola)
are compared with Schistosoma mansoni, which has lost both genes. Cardicola
forsteri (Aporocotylidae) is the closest relative of the schistosomes that still
carries VHL; it shares the Diplostomida-stem loss of EGLN.

Input : Q28_microsynteny_table.csv  (sibling file)
Output: Figure3_microsynteny.{png,svg}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch

HERE = os.path.dirname(os.path.abspath(__file__))
CSV  = os.path.join(HERE, "Q28_microsynteny_table.csv")

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "svg.fonttype": "none", "pdf.fonttype": 42, "figure.dpi": 120,
})

SPECIES = [
    ("clonorchis_sinensis",    "Clonorchis sinensis",    "WBPS19 \u00b7 PRJDA72781"),
    ("opisthorchis_viverrini", "Opisthorchis viverrini", "WBPS19 \u00b7 PRJNA222628 \u00b7 opera_v5"),
    ("fasciola_hepatica",      "Fasciola hepatica",      "WBPS19 \u00b7 PRJEB58756 \u00b7 FhHiC23"),
    ("cardicola_forsteri",     "Cardicola forsteri",     "GCA_025895645.1 \u00b7 contig, unannotated \u00b7 orthologues located by tBLASTn"),
    ("schistosoma_mansoni",    "Schistosoma mansoni",    "WBPS19 \u00b7 PRJEA36577 \u00b7 SM_V10"),
]
LOSER = {"VHL":  {"schistosoma_mansoni"},
         "EGLN": {"schistosoma_mansoni", "cardicola_forsteri"}}
ANCHORS = {
    "VHL":  {"Smp_050570": "#3b5c9a", "Smp_137090": "#6f8f1e", "Smp_135560": "#8e2d5a"},
    "EGLN": {"Smp_019760": "#3b5c9a", "Smp_142770": "#6f8f1e", "Smp_132940": "#8e2d5a"},
}
FOCAL = {"VHL": "#1b8a7a", "EGLN": "#e3820e"}
GREY  = "#d2d2d2"
STEP  = 1.32
NOTES = {
    ("VHL", "schistosoma_mansoni"):
        "both flanking genes present and adjacent; 36.5 kb between them carries no VHL remnant (best tBLASTn E = 0.61)",
    ("VHL", "cardicola_forsteri"):
        "VHL present on a single 189 kb contig, 9.1 kb from Smp_050570 and 7.4 kb from Smp_135560",
    ("EGLN", "schistosoma_mansoni"):
        "upstream pair present; EGLN and Smp_142770 absent, no remnant in 250 kb (best tBLASTn E = 2.1)",
    ("EGLN", "cardicola_forsteri"):
        "upstream pair present and 12.5 kb apart on one 631 kb contig; EGLN absent genome-wide (no hit at E \u2264 1e-4)",
    ("EGLN", "fasciola_hepatica"):
        "no neighbour shared with the other species \u2014 locus not comparable",
}


def gene_arrow(ax, x, y, strand, color, w=0.74, h=0.30):
    head = 0.30 * w
    if strand == "+":
        ax.add_patch(FancyArrow(x - w / 2, y, w, 0, width=h, head_width=h * 1.7,
                     head_length=head, length_includes_head=True,
                     color=color, linewidth=0, zorder=3))
    else:
        ax.add_patch(FancyArrow(x + w / 2, y, -w, 0, width=h, head_width=h * 1.7,
                     head_length=head, length_includes_head=True,
                     color=color, linewidth=0, zorder=3))


def draw_panel(ax, df, locus, title):
    sub  = df[df["locus"] == locus]
    anch = ANCHORS[locus]
    lost = LOSER[locus]
    yof  = {sp: (len(SPECIES) - 1 - i) * STEP for i, (sp, _, _) in enumerate(SPECIES)}
    for sp, disp, cap in SPECIES:
        row = sub[sub["species"] == sp].sort_values("start").reset_index(drop=True)
        y, n = yof[sp], len(row)
        if n == 0:
            continue
        xs = np.arange(n) - (n - 1) / 2.0
        ax.plot([xs[0] - 0.5, xs[-1] + 0.5], [y, y], color="#444", lw=1.0, zorder=1)
        for xi, (_, g) in zip(xs, row.iterrows()):
            smp, off = g["sm_ortholog"], g["offset"]
            if sp not in lost and off == 0:
                col = FOCAL[locus]
                ax.text(xi, y + 0.42, locus, ha="center", va="bottom",
                        fontsize=10, fontweight="bold", color=FOCAL[locus])
            elif isinstance(smp, str) and smp in anch:
                col = anch[smp]
            else:
                col = GREY
            gene_arrow(ax, xi, y, g["strand"], col)
        ax.text(-9.6, y + 0.12, disp, ha="left", va="center", fontstyle="italic", fontsize=11)
        ax.text(-9.6, y - 0.28, cap, ha="left", va="center", fontsize=7.3,
                color=("#b42020" if sp in lost else "#777"))
        note = NOTES.get((locus, sp))
        if note:
            ax.text(0, y - 0.62, note, ha="center", va="center", fontsize=8.0,
                    color=("#b42020" if sp in lost else "#777"))
    ax.text(-9.6, (len(SPECIES) - 1) * STEP + 0.80, title, ha="left", va="bottom",
            fontsize=12.5, fontweight="bold")
    handles = [Patch(fc=c, ec="none", label=g) for g, c in anch.items()]
    handles.append(Patch(fc=GREY, ec="none", label="no detected ortholog"))
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.045),
              ncol=2, frameon=False, fontsize=8.2, handlelength=1.1,
              columnspacing=1.1, handletextpad=0.5)
    ax.set_xlim(-9.8, 6.8)
    ax.set_ylim(-0.95, (len(SPECIES) - 1) * STEP + 1.05)
    ax.axis("off")


def main(outdir=HERE):
    df = pd.read_csv(CSV)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14.2, 10.4))
    draw_panel(ax1, df, "VHL",
               "VHL is cleanly excised, and the locus is intact in its closest VHL-bearing relative")
    draw_panel(ax2, df, "EGLN",
               "EGLN \u2014 the upstream block is conserved in both Diplostomida")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.03, hspace=0.30)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"Figure3_microsynteny.{ext}"),
                    dpi=200, bbox_inches="tight", facecolor="white")
    return fig


if __name__ == "__main__":
    main()
    plt.close("all")
