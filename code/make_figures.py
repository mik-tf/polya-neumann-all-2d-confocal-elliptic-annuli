#!/usr/bin/env python3
"""Vector figures for the Neumann Polya paper on confocal elliptic annuli.

Run from the paper directory:  python3 -I code/make_figures.py
Reads the certificate logs in results/ (Newton probe) and the box tables that are
transcribed below from results/stage*_O0.txt; writes figures/*.pdf and intro/figures/*.pdf.
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "font.family": "serif", "mathtext.fontset": "cm",
    "font.size": 8, "axes.linewidth": 0.6, "figure.dpi": 150,
})

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIG = os.path.join(ROOT, "figures")
IFIG = os.path.join(ROOT, "intro", "figures")
os.makedirs(FIG, exist_ok=True)
os.makedirs(IFIG, exist_ok=True)

# colours (colour-blind safe)
C = {"thin": "#9ecae1", "outer": "#c7e9c0", "wall": "#fdd0a2", "stair": "#dadaeb",
     "lift": "#fcbba1", "strip": "#fde0dd", "edge": "#444444"}

# (mu1_lo, mu1_hi, h_lo, h_hi) boxes transcribed from the certificate logs
STAGE2_A = [(0, .15, 0, .150499999), (.15, .35, 0, .164999999), (.35, .5, 0, .224999999),
            (.5, .75, 0, .294999999), (.75, 1.0, 0, .379999999), (1.0, 1.5, 0, .444999999),
            (1.5, 2.4, 0, .564999999), (2.4, 9, 0, .649999999)]
STAGE2_B = [(.64, 1.0, 2.40), (1.0, 1.5, 2.40), (1.5, 2.0, 2.40), (2.0, 2.3, 2.40), (2.3, 2.6, 2.40),
            (2.6, 2.95, 2.30), (2.95, 3.3, 2.30), (3.3, 4.1, 1.90), (4.1, 4.8, 1.35),
            (4.8, 5.55, .55), (5.55, 6.2, 0.0), (6.2, 99, 0.0)]
STAGE3_S1 = [(2.3, 2.4, .56, 2.6), (1.9, 2.3, .56, 3.3), (1.5, 1.9, .56, 4.1), (1.35, 1.5, .44, 4.1),
             (1.2, 1.35, .44, 1.5), (1.2, 1.35, 1.5, 2.9), (1.2, 1.35, 2.9, 4.8)]
STAGE3_S3 = [(1.0, 1.2, 2.8, 4.8), (.875, 1.0, 3.2, 4.8), (.75, .875, 3.45, 4.8), (.55, .75, 3.8, 4.8),
             (.5, .55, 4.0, 5.05), (.35, .5, 4.35, 5.05), (.3, .35, 4.65, 5.05), (.25, .3, 4.85, 5.05)]
STAGE3_S4 = [(1.1, 1.2, .44, 1.25), (1.0, 1.1, .44, 1.1), (.85, 1.0, .375, 1.0), (.75, .85, .375, .8),
             (.65, .75, .29, .75), (.5, .65, .29, .38)]
STAGE4_S1 = [(1.1, 1.2, 1.25, 2.8), (1.0, 1.1, 1.1, 2.8), (.875, 1.0, 1.0, 3.2), (.8125, .875, .8, 3.45),
             (.75, .8125, .8, 3.45)]
STAGE4_S3 = [(.15, .25, 3.95, 5.05), (.25, .35, 3.65, 4.85), (.35, .5, 3.2, 4.35), (.5, .65, 3.0, 4.0),
             (.65, .75, 2.6, 3.8)]
STAGE4_S4 = [(.65, .75, .75, 1.45), (.55, .65, .38, .7), (.5, .55, .38, .59), (.425, .5, .22, .308)]
STRIPS = [  # id, mu1 range, h range, slabs
    (1, 0, .075, .150, 1.200, 302410065), (2, 0, .075, 1.200, 4.070, 3260664185),
    (3, .075, .150, .150, 1.200, 62960222), (4, .075, .150, 1.200, 4.000, 712587428),
    (5, .150, .250, .164, 1.200, 22314698), (6, .150, .250, 1.200, 3.950, 127534941),
    (7, .250, .350, .164, 1.200, 68645660), (8, .250, .350, 1.200, 3.650, 110680044),
    (9, .350, .425, .224, 3.200, 105974885), (10, .425, .500, .307, 3.200, 56231713),
    (11, .500, .550, .589, 3.000, 19089130), (12, .550, .650, .699, 3.000, 13442721),
    (13, .650, .750, 1.449, 2.600, 2910520)]


def rect(ax, b, fc, ec=None, lw=0.3, z=1, alpha=1.0):
    x0, x1, y0, y1 = b
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=fc, ec=ec or C["edge"], lw=lw, zorder=z, alpha=alpha))


def atlas(ax, xmax, ymax, labels=True, strip_labels=True):
    big = 99
    # right wall mu1 >= 2.4 (Stage 2 front B) and outer bands
    rect(ax, (2.4, big, 0, big), C["outer"], lw=0, z=0)
    for lo, hi, m in STAGE2_B:
        if m > 0:
            rect(ax, (m, big, lo, hi), C["outer"], lw=0.3, z=1)
    rect(ax, (0, big, 5.55, big), C["wall"], lw=0, z=0)       # top, Stage 2
    rect(ax, (0, big, 5.05, 5.55), C["wall"], lw=0.3, z=1)    # Stage 3 top wall
    rect(ax, (0, big, 4.07, 5.05), C["wall"], lw=0.0, z=0.5)  # Stage 4 top wall (approx. fill)
    rect(ax, (1.2, big, 0, big), C["outer"], lw=0, z=0.2)
    for b in STAGE3_S1 + STAGE4_S1:
        rect(ax, b, C["outer"], z=1.2)
    for b in STAGE3_S3 + STAGE4_S3:
        rect(ax, b, C["stair"], z=1.3)
    for b in STAGE3_S4 + STAGE4_S4:
        rect(ax, b, C["lift"], z=1.3)
    for (lo, hi, y0, y1) in [(a, b, c, d) for (a, b, c, d) in STAGE2_A]:
        rect(ax, (lo, min(hi, 99), 0, y1), C["thin"], z=1.4)
    for (i, a, b, c, d, s) in STRIPS:
        rect(ax, (a, b, c, d), C["strip"], ec="#b30000", lw=0.5, z=2)
        if strip_labels:
            ax.text((a + b) / 2, (c + d) / 2, str(i), ha="center", va="center", fontsize=5.2, color="#7f0000", zorder=3)
    ax.axvline(0, color="k", lw=1.2, zorder=5)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_xlabel(r"inner confocal radius $\mu_1$")
    ax.set_ylabel(r"width $h=\mu_2-\mu_1$")


def legend_patches():
    from matplotlib.patches import Patch
    return [Patch(fc=C["thin"], ec=C["edge"], label="thin ring, $h\\leq h_{\\rm thin}(\\mu_1)$"),
            Patch(fc=C["outer"], ec=C["edge"], label="right wall / outer bands"),
            Patch(fc=C["wall"], ec=C["edge"], label="top wall (large $h$)"),
            Patch(fc=C["stair"], ec=C["edge"], label="upper staircase"),
            Patch(fc=C["lift"], ec=C["edge"], label="lower lift"),
            Patch(fc=C["strip"], ec="#b30000", label="13 final strips")]


def fig_atlas(path):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.9), gridspec_kw={"width_ratios": [1, 1.25]})
    atlas(a, 2.8, 6.4, strip_labels=False)
    a.set_title("(a) overview", fontsize=8)
    a.add_patch(Rectangle((0, .15), .75, 3.92, fill=False, ec="k", lw=0.8, ls="--", zorder=6))
    atlas(b, 1.3, 5.3)
    b.set_title("(b) compact core, magnified; black line: focal slit $\\mu_1=0$", fontsize=8)
    fig.legend(handles=legend_patches(), loc="lower center", ncol=3, fontsize=6.5, frameon=False)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(path)
    plt.close(fig)


def confocal_curve(mu, n=400):
    nu = np.linspace(0, 2 * np.pi, n)
    return np.cosh(mu) * np.cos(nu), np.sinh(mu) * np.sin(nu)


def draw_annulus(ax, mu1, mu2, slit=False):
    x2, y2 = confocal_curve(mu2)
    ax.fill(x2, y2, fc="#d9e6f2", ec="k", lw=0.9, zorder=1)
    if slit:
        ax.plot([-1, 1], [0, 0], color="#b30000", lw=2.6, solid_capstyle="butt", zorder=4)
    else:
        x1, y1 = confocal_curve(mu1)
        ax.fill(x1, y1, fc="white", ec="k", lw=0.9, zorder=2)
    for mu in np.linspace(max(mu1, 0), mu2, 5)[1:-1]:
        x, y = confocal_curve(mu)
        ax.plot(x, y, color="#7f7f7f", lw=0.3, zorder=3)
    for s in (-1, 1):
        ax.plot([s], [0], "k.", ms=3, zorder=5)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def fig_geometry(path):
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.5))
    draw_annulus(axs[0], 0.5, 1.2)
    axs[0].set_title(r"(a) $\Omega(0.5,\,1.2)$", fontsize=8)
    draw_annulus(axs[1], 0.0, 1.2, slit=True)
    axs[1].set_title(r"(b) focal slit: $\Omega(0,\,1.2)$", fontsize=8)
    axs[1].annotate("insulated slit\n$[-1,1]\\times\\{0\\}$", xy=(0.4, 0.0), xytext=(0.9, 1.35), fontsize=6.5,
                    arrowprops=dict(arrowstyle="-", lw=0.5), color="#b30000")
    axs[1].annotate("foci $(\\pm1,0)$", xy=(1, 0), xytext=(1.0, -1.45), fontsize=6.5,
                    arrowprops=dict(arrowstyle="-", lw=0.5))
    # (c) thin ring
    draw_annulus(axs[2], 1.0, 1.15)
    axs[2].set_title(r"(c) thin ring, $h=0.15$", fontsize=8)
    for ax in axs:
        ax.set_xlim(-2.2, 2.2)
        ax.set_ylim(-1.9, 1.9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def parse_newton():
    rows = {}
    p = os.path.join(ROOT, "results", "stage1_newton_probe_out.txt")
    if not os.path.exists(p):
        return rows
    for ln in open(p, encoding="utf-8"):
        m = re.match(r"ANN\s+mu1=([\d.]+)\s+h=([\d.]+).*min_margin=([+-][\d.]+)", ln)
        if m:
            rows.setdefault(float(m.group(1)), []).append((float(m.group(2)), float(m.group(3))))
    return rows


def fig_slack(path):
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.5))
    # (a) remaining compact-core area
    labs = ["after\nStage 2", "after\nStage 3", "after\nStage 4", "after\nStage 5"]
    vals = [9.738425, 4.054925, 2.215200, 0.0]
    axs[0].bar(range(4), vals, color=["#9ecae1", "#6baed6", "#3182bd", "#08519c"], width=0.65)
    for i, v in enumerate(vals):
        axs[0].text(i, v + 0.15, f"{v:.6f}", ha="center", fontsize=5.8)
    axs[0].set_xticks(range(4))
    axs[0].set_xticklabels(labs, fontsize=6)
    axs[0].set_ylabel("uncovered area in $(\\mu_1,h)$")
    axs[0].set_ylim(0, 11.3)
    axs[0].set_title("(a) closure of the plane", fontsize=8)
    # (b) normalized margins from the exact probe
    rows = parse_newton()
    cmap = plt.get_cmap("viridis")
    keys = sorted(rows)
    for i, k in enumerate(keys):
        d = sorted(rows[k])
        axs[1].plot([x[0] for x in d], [x[1] for x in d], "o-", ms=2, lw=0.7, color=cmap(i / max(len(keys) - 1, 1)),
                    label=f"$\\mu_1={k:g}$")
    axs[1].axhline(0, color="#b30000", lw=0.8)
    axs[1].set_xscale("log")
    axs[1].set_xlabel("width $h$")
    axs[1].set_ylabel("min normalized margin")
    axs[1].yaxis.label.set_size(5.5)
    axs[1].legend(fontsize=6.5, ncol=2, frameon=False)
    axs[1].set_title("(b) exact-spectrum probe", fontsize=8)
    # (c) slabs per strip
    ids = [s[0] for s in STRIPS]
    sl = [s[5] for s in STRIPS]
    axs[2].bar(ids, np.log10(sl), color="#fb6a4a", width=0.7)
    axs[2].set_xlabel("strip")
    axs[2].set_ylabel("$\\log_{10}$ (certified slabs)")
    axs[2].set_xticks(ids)
    axs[2].tick_params(axis="x", labelsize=5.5)
    axs[2].set_title("(c) work per final strip", fontsize=8)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_intro_shapes(path):
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.2))
    x, y = confocal_curve(1.0)
    axs[0].fill(x, y, fc="#d9e6f2", ec="k", lw=0.9)
    axs[0].set_title("a solid drum", fontsize=8)
    draw_annulus(axs[1], 0.45, 1.0)
    axs[1].set_title("a drum with a hole", fontsize=8)
    draw_annulus(axs[2], 0.0, 1.0, slit=True)
    axs[2].set_title("a drum with a crack", fontsize=8)
    for ax in axs:
        ax.set_aspect("equal")
        ax.set_xlim(-1.9, 1.9)
        ax.set_ylim(-1.3, 1.3)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_intro_map(path):
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    atlas(ax, 1.3, 5.3, strip_labels=False)
    ax.set_xlabel("how far the hole sits from the centre")
    ax.set_ylabel("how wide the ring is")
    fig.legend(handles=legend_patches(), loc="lower center", ncol=2, fontsize=6.2, frameon=False)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    fig_geometry(os.path.join(FIG, "fig_geometry.pdf"))
    fig_atlas(os.path.join(FIG, "fig_atlas.pdf"))
    fig_slack(os.path.join(FIG, "fig_slack.pdf"))
    fig_intro_shapes(os.path.join(IFIG, "fig_intro_drums.pdf"))
    fig_intro_map(os.path.join(IFIG, "fig_intro_map.pdf"))
    print("figures written")
