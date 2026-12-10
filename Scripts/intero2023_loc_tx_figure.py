#!/usr/bin/env python
"""
intero2023_loc_tx_figure.py -- draft figure for the "is breathing depth a major contributor?" analyses
(exploratory LOC-T / E24 and LOC-X, 2026-12-10), drawn only from the committed group-level tables.

  python Scripts/intero2023_loc_tx_figure.py

A: within-run variance partitioning (unique breathing, shared, unique task), three data sets, four regions
B: unique share of depth vs the assumed reliability of the block / epoch depth measure (errors-in-variables)
Output: Figures/localizer/loc_breathing_variance.png
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import intero2023_glm_common as g
RD = os.path.join(g.REPO, "Analysis", "results")
FIG = os.path.join(g.REPO, "Figures", "localizer")
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, SURF, GRID, MIDG = "#0b0b0b", "#52514e", "#fcfcfb", "#e4e3df", "#b9b7b1"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.titlesize": 10,
                     "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF})
ROIS = [("caren_AInsL", "Left anterior insula"), ("caren_AInsR", "Right anterior insula"),
        ("caren_dACC", "Dorsal ACC"), ("cortex_gm", "Cortical grey matter")]
DS = [("ours (LOC-G)", "Localizer, this study", "Intero / Extero / Match"),
      ("2023 (LOC-I)", "Localizer, 2023 data", "Intero / Extero / Match"),
      ("breathing runs (E21)", "Breathing runs", "paced vs free")]


def main():
    C = pd.concat([pd.read_csv(os.path.join(RD, f)) for f in
                   ("EXPLORATORY_LOC_T_commonality.csv", "EXPLORATORY_E24_commonality.csv")])
    X = pd.read_csv(os.path.join(RD, "EXPLORATORY_LOC_X_reliability.csv"))
    fig = plt.figure(figsize=(11.5, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=.32)
    ax = fig.add_subplot(gs[0])
    ylab, y = [], 0.6
    yt = []
    for di, (dk, dlab, task) in enumerate(DS):
        for rk, rlab in ROIS:
            v = C[(C.dataset == dk) & (C.roi == rk)].set_index("term")
            ub, sh, uc = 100 * v.loc["unique_B", "estimate"], 100 * max(v.loc["shared", "estimate"], 0), 100 * v.loc["unique_C", "estimate"]
            ax.barh(y, ub, color=BLUE, height=.72, edgecolor=SURF, lw=.6)
            ax.barh(y, sh, left=ub, color=MIDG, height=.72, edgecolor=SURF, lw=.6)
            ax.barh(y, uc, left=ub + sh, color=ORANGE, height=.72, edgecolor=SURF, lw=.6)
            lo, hi = 100 * v.loc["unique_B", "ci_lo"], 100 * v.loc["unique_B", "ci_hi"]
            ax.plot([lo, hi], [y - .44, y - .44], color=BLUE, lw=1.1, solid_capstyle="butt")
            yt.append(y); ylab.append(rlab)
            y += 1
        ax.text(-0.5, y - 4.5 - .55, f"{dlab} ({task})", ha="left", va="bottom", fontsize=8.4, fontweight="bold",
                color=INK, transform=ax.get_yaxis_transform() if False else ax.transData)
        y += 1.1
    ax.set_yticks(yt); ax.set_yticklabels(ylab, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 21)
    ax.set_xlabel("% of within-run block-to-block BOLD variance")
    ax.xaxis.grid(True, color=GRID, lw=.6); ax.set_axisbelow(True)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax.legend(handles=[Patch(color=BLUE, label="Breathing depth + rate only"), Patch(color=MIDG, label="Shared"),
                       Patch(color=ORANGE, label="Task only"),
                       Line2D([], [], color=BLUE, lw=1.1, label="95% CI, breathing only")],
              loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=4, frameon=False, fontsize=7.8)
    ax.set_title("A  Breathing and task explain similar, small shares", loc="left", pad=16)
    # B
    bx = fig.add_subplot(gs[1])
    cols = {"ours (LOC-G)": BLUE, "breathing runs (E21)": AQUA, "2023 (LOC-I)": ORANGE}
    for dk, dlab, _ in DS:
        d = X[(X.dataset == dk) & (X.roi == "cortex_gm") & X.scenario.str.startswith("rho") & X.identified & (X.rho >= .5)]
        d = d.sort_values("rho")
        bx.fill_between(d.rho, 100 * d.ur2_ci90_lo, 100 * d.ur2_ci90_hi, color=cols[dk], alpha=.15, lw=0)
        bx.plot(d.rho, 100 * d.unique_r2_depth, "-o", color=cols[dk], ms=4, lw=1.5, label=dlab)
        own = X[(X.dataset == dk) & (X.roi == "cortex_gm") & X.scenario.str.startswith("own") & X.identified]
        if len(own):
            bx.plot(own.rho, 100 * own.unique_r2_depth, "s", ms=8, mfc=SURF, mec=cols[dk], mew=1.8)
    bx.set_xlim(1.03, .47)
    bx.set_ylim(0, 22)
    bx.set_xlabel("Assumed reliability of the depth measure")
    bx.set_ylabel("Depth-only share of BOLD variance (%)")
    bx.yaxis.grid(True, color=GRID, lw=.6); bx.set_axisbelow(True)
    bx.plot([], [], "s", ms=7, mfc=SURF, mec=INK2, mew=1.5, label="Measured reliability")
    bx.legend(frameon=False, fontsize=7.8, loc="upper left")
    bx.text(.98, .03, "Cortical grey matter; shaded = 90% CI.\n2023 data: identified only at reliability 1.",
            transform=bx.transAxes, ha="right", va="bottom", fontsize=7.2, color=INK2)
    bx.set_title("B  Even at half reliability, depth stays a minority", loc="left", pad=16)
    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, "loc_breathing_variance.png")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
