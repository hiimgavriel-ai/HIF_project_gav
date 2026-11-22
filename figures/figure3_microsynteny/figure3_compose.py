#!/usr/bin/env python3
"""
Figure 3 - Microsynteny of the VHL and EGLN loci across Trematoda.

Shows that in Schistosoma mansoni (where EGLN and VHL are both lost) the genes
that flank VHL / EGLN in the three VHL/EGLN-retaining trematodes
(Clonorchis, Opisthorchis, Fasciola) remain in the neighbourhood, with the
focal gene itself cleanly excised.

Input : Q28_microsynteny_table.csv  (sibling file)
Output: Figure3_microsynteny.{png,svg}

Columns of the input table:
  species, locus (VHL|EGLN), offset (position relative to focal gene, 0 = focal),
  gene_id, seqid, start, end, strand, sm_ortholog (best S. mansoni hit), sm_bits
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
    ("schistosoma_mansoni",    "Schistosoma mansoni",    "WBPS19 \u00b7 PRJEA36577 \u00b7 SM_V10 \u00b7 ingroup \u2014 EGLN and VHL both lost"),
]
ANCHORS = {
    "VHL":  {"Smp_050570": "#3b5c9a", "Smp_137090": "#6f8f1e", "Smp_135560": "#8e2d5a"},
    "EGLN": {"Smp_019760": "#3b5c9a", "Smp_142770": "#6f8f1e", "Smp_132940": "#8e2d5a"},
}
FOCAL = {"VHL": "#1b8a7a", "EGLN": "#e3820e"}   # the lost gene itself: teal / orange
GREY  = "#d2d2d2"
LOST  = "schistosoma_mansoni"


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
    yof  = {sp: (len(SPECIES) - 1 - i) for i, (sp, _, _) in enumerate(SPECIES)}
    for sp, disp, cap in SPECIES:
        row = sub[sub["species"] == sp].sort_values("start").reset_index(drop=True)
        y, n = yof[sp], len(row)
        xs = np.arange(n) - (n - 1) / 2.0
        ax.plot([xs[0] - 0.5, xs[-1] + 0.5], [y, y], color="#444", lw=1.0, zorder=1)
        for xi, (_, g) in zip(xs, row.iterrows()):
            smp, off = g["sm_ortholog"], g["offset"]
            if sp != LOST and off == 0:
                col = FOCAL[locus]
                ax.text(xi, y + 0.42, locus, ha="center", va="bottom",
                        fontsize=10, fontweight="bold", color=FOCAL[locus])
            elif isinstance(smp, str) and smp in anch:
                col = anch[smp]
            else:
                col = GREY
            gene_arrow(ax, xi, y, g["strand"], col)
        ax.text(-7.2, y + 0.12, disp, ha="left", va="center", fontstyle="italic", fontsize=11)
        ax.text(-7.2, y - 0.30, cap, ha="left", va="center", fontsize=7.3,
                color=("#b42020" if sp == LOST else "#777"))
    y0 = yof[LOST]
    note = ("no gene between \u2014 36.5 kb; tBLASTn finds no VHL remnant (best E = 0.61)"
            if locus == "VHL" else
            "EGLN absent \u2014 flanking block present, locus itself deleted")
    ax.text(0, y0 - 0.72, note, ha="center", va="center", fontsize=8.2, color="#b42020")
    ax.text(-7.2, len(SPECIES) - 0.25 + 0.55, title, ha="left", va="bottom",
            fontsize=12.5, fontweight="bold")
    handles = [Patch(fc=c, ec="none", label=g) for g, c in anch.items()]
    handles.append(Patch(fc=GREY, ec="none", label="no detected ortholog"))
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.18),
              ncol=2, frameon=False, fontsize=8.2, handlelength=1.1,
              columnspacing=1.1, handletextpad=0.5)
    ax.set_xlim(-7.4, 6.8); ax.set_ylim(-1.3, len(SPECIES) - 0.1 + 0.4); ax.axis("off")


def main():
    df = pd.read_csv(CSV)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12.6, 8.2))
    draw_panel(ax1, df, "VHL",
               "VHL is cleanly excised \u2014 its two flanking genes remain adjacent in Schistosoma")
    draw_panel(ax2, df, "EGLN",
               "EGLN \u2014 the upstream block is conserved, the downstream side has rearranged")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.03, hspace=0.35)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(HERE, f"Figure3_microsynteny.{ext}"),
                    dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
