#!/usr/bin/env python3
"""
Figure 4 - VHL and EGLN expression in Fasciola hepatica (single cell + spatial).

Three UMAP panels (author cell-type annotation; EGLN detection; VHL detection),
panel (a) cell-type transcript enrichment, panel (b) resolution-dependent
co-occurrence odds.

Inputs (sibling files):
  Q27_umap_cells.csv                 per-cell UMAP coords, cell_type, library, EGLN, VHL counts
  Q15_celltype_enrichment.csv        geometric-mean OE + FDR per gene x cell type (diamonds)
  Q15_per_library_OE.csv             per-library OE per gene x cell type (open circles)
  Q15_coexpression_by_resolution.csv OR (+95% CI) that an EGLN+ unit is VHL+ at 3 resolutions
Output: Figure4_scRNA.{png,svg}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.ticker import NullFormatter
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
def load(n): return pd.read_csv(os.path.join(HERE, n))

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "svg.fonttype": "none", "pdf.fonttype": 42, "figure.dpi": 120})

cells = load("Q27_umap_cells.csv")
enr   = load("Q15_celltype_enrichment.csv")
oe    = load("Q15_per_library_OE.csv")
cox   = load("Q15_coexpression_by_resolution.csv")

EGLN_C, VHL_C, GREY = "#e07b20", "#1b9e8a", "#d9d9d9"
n_total = len(cells)
n_egln = int((cells.EGLN > 0).sum()); n_vhl = int((cells.VHL > 0).sum())
order  = enr[enr.gene == "EGLN"].sort_values("OE_gm", ascending=False)["cell_type"].tolist()
ctypes = list(cells.cell_type.value_counts().index)
pal = plt.cm.tab20(np.linspace(0, 1, 20)); cmap = {ct: pal[i] for i, ct in enumerate(ctypes)}


def ub(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)


def main():
    fig = plt.figure(figsize=(16.5, 7.8))
    outer = GridSpec(1, 2, width_ratios=[1.32, 1.0], wspace=0.14,
                     left=0.015, right=0.985, top=0.82, bottom=0.09)
    Lg = GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.04)
    Rg = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[3.0, 0.9], hspace=0.95)

    ax1 = fig.add_subplot(Lg[0]); ub(ax1)
    for ct in ctypes:
        m = cells.cell_type == ct
        ax1.scatter(cells.UMAP1[m], cells.UMAP2[m], s=1.3, c=[cmap[ct]], linewidths=0, rasterized=True)
    for ct in ctypes:
        m = cells.cell_type == ct
        ax1.text(cells.UMAP1[m].median(), cells.UMAP2[m].median(), ct, fontsize=5.0, ha="center", va="center")
    ax1.set_title("15 annotated cell types", fontsize=8.3, color="#333", pad=4)
    ax1.annotate("UMAP 1", xy=(0.02, 0.015), xycoords="axes fraction", fontsize=6.5, color="#555")
    ax1.annotate("UMAP 2", xy=(0.012, 0.03), xycoords="axes fraction", fontsize=6.5, color="#555", rotation=90)

    ax2 = fig.add_subplot(Lg[1]); ub(ax2)
    m = cells.EGLN > 0
    ax2.scatter(cells.UMAP1[~m], cells.UMAP2[~m], s=1.1, c=GREY, linewidths=0, rasterized=True)
    ax2.scatter(cells.UMAP1[m],  cells.UMAP2[m],  s=2.4, c=EGLN_C, linewidths=0, rasterized=True)
    ax2.set_title(f"EGLN: {n_egln:,}/{n_total:,} ({100*n_egln/n_total:.1f}%)", fontsize=8.3, color=EGLN_C, pad=4)

    ax3 = fig.add_subplot(Lg[2]); ub(ax3)
    m = cells.VHL > 0
    ax3.scatter(cells.UMAP1[~m], cells.UMAP2[~m], s=1.1, c=GREY, linewidths=0, rasterized=True)
    ax3.scatter(cells.UMAP1[m],  cells.UMAP2[m],  s=2.0, c=VHL_C, linewidths=0, rasterized=True)
    ax3.set_title(f"VHL: {n_vhl:,}/{n_total:,} ({100*n_vhl/n_total:.1f}%)", fontsize=8.3, color=VHL_C, pad=4)

    # panel a
    axa = fig.add_subplot(Rg[0])
    ypos = {ct: (len(order)-1-i) for i, ct in enumerate(order)}
    FLOOR = 0.01; clip = lambda v: float(np.clip(v, FLOOR, 60))
    for gene, col, off in [("EGLN", EGLN_C, 0.16), ("VHL", VHL_C, -0.16)]:
        sub = oe[oe.gene == gene]
        for ct in order:
            s = sub[sub.cell_type == ct]
            if len(s) == 0: continue
            y = ypos[ct] + off; jit = (np.random.RandomState(42).rand(len(s))-0.5)*0.11
            axa.scatter([clip(v) for v in s.OE], y+jit, s=16, facecolors="none",
                        edgecolors=col, linewidths=0.8, zorder=2)
        e = enr[enr.gene == gene].set_index("cell_type")
        for ct in order:
            if ct not in e.index: continue
            row = e.loc[ct]; y = ypos[ct]+off; filled = row.q_BH < 0.1
            axa.scatter(clip(row.OE_gm), y, marker="D", s=70,
                        facecolors=(col if filled else "white"), edgecolors=col, linewidths=1.3, zorder=4)
    axa.axvline(1.0, ls="--", color="#555", lw=1)
    axa.set_xscale("log"); axa.set_xlim(FLOOR*0.8, 70)
    axa.set_xticks([0.01, 0.1, 1, 10]); axa.set_xticklabels(["<0.01", "0.1", "1", "10"])
    axa.xaxis.set_minor_formatter(NullFormatter())
    axa.set_yticks(range(len(order))); axa.set_yticklabels(list(reversed(order)), fontsize=8)
    axa.set_ylim(-0.6, len(order)-0.4)
    axa.set_xlabel("cell-type transcript enrichment (observed / expected from cell-type depth)", fontsize=8.5)
    axa.set_title("a   EGLN is a vitellocyte gene; VHL is broadly expressed", loc="left",
                  fontsize=10.5, fontweight="bold")
    for s in ["top", "right"]: axa.spines[s].set_visible(False)
    axa.legend(handles=[Line2D([0],[0],marker="D",color="none",markerfacecolor="none",
                               markeredgecolor=EGLN_C,markersize=8,label="EGLN"),
                        Line2D([0],[0],marker="D",color="none",markerfacecolor="none",
                               markeredgecolor=VHL_C,markersize=8,label="VHL")],
               loc="lower right", frameon=False, fontsize=9)
    axa.text(0.0, -0.145,
             "open circles = individual 10x libraries (\u226510 cells of that type);  diamond = geometric mean;  "
             "filled = FDR < 0.1   \u2014   sign test across libraries (10 libraries, "
             f"{n_total:,} cells)",
             transform=axa.transAxes, fontsize=6.5, color="#666", va="top")

    # panel b
    axb = fig.add_subplot(Rg[1])
    rows = list(cox.itertuples(index=False)); ylab = []
    for i, r in enumerate(rows):
        y = len(rows)-1-i
        axb.plot([r.lo, r.hi], [y, y], color="#333", lw=1.4, zorder=2)
        axb.scatter(r.OR, y, s=42, color="#222", zorder=3)
        ylab.append(f"{r.level}\n{r.adjust}")
    axb.axvline(1.0, ls="--", color="#555", lw=1)
    axb.set_xscale("log"); axb.set_xlim(0.5, 4)
    axb.set_xticks([0.5, 1, 2, 4]); axb.set_xticklabels(["0.5", "1", "2", "4"])
    axb.xaxis.set_minor_formatter(NullFormatter())
    axb.set_yticks(range(len(rows))); axb.set_yticklabels(list(reversed(ylab)), fontsize=7.6)
    axb.set_ylim(-0.6, len(rows)-0.4)
    axb.set_xlabel("odds that an EGLN-positive unit is also VHL-positive (95 % CI)", fontsize=8.5)
    axb.set_title("b   Apparent co-occurrence disappears once cell identity is resolved", loc="left",
                  fontsize=10.5, fontweight="bold")
    for s in ["top", "right"]: axb.spines[s].set_visible(False)

    fig.suptitle("Figure 4.  VHL and EGLN are expressed in Fasciola hepatica, with contrasting "
                 "cell-type distributions", x=0.015, ha="left", fontsize=14, fontweight="bold", y=0.95)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(HERE, f"Figure4_scRNA.{ext}"), dpi=190, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
