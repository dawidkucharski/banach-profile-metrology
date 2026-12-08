"""Compact two-panel figure: uncertainty contributions and revolution scatter (A4)."""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["pdf.fonttype"] = 42   # TrueType, no Type 3 fonts
matplotlib.rcParams["ps.fonttype"] = 42
import numpy as np
import pandas as pd
import json

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402

OUT = Path(__file__).resolve().parent
matplotlib.rcParams.update({"font.size": 8, "axes.titlesize": 8.5,
                            "axes.labelsize": 8, "legend.fontsize": 7})

FOLDER = PROJECT / "results/bearing_ball_profile_analysis/bearing_ball_1_waxed7_s4_auto_h8_close"


def make_uncertainty() -> None:
    budget = json.load(open(FOLDER / "uncertainty_budget.json"))
    rows = []
    for key, label in [("mean_profile_roundness_RONt_nm", "mean RONt"),
                       ("mean_profile_roundness_RONq_nm", "mean RONq"),
                       ("mean_profile_Ra_nm", "mean Ra"),
                       ("mean_profile_banach_linf_nm", "mean $L_\\infty$")]:
        b = budget[key]
        rows.append([label, b["u_A_nm"], b["u_B_mc_nm"], b["u_c_nm"]])
    df = pd.DataFrame(rows, columns=["descriptor", "u_A", "u_B", "u_c"])
    # Deterministic layout: each legend lives in its own dedicated grid row,
    # so it can never overlap any axis or any other label.
    fig = plt.figure(figsize=(3.8, 3.5))
    gs = fig.add_gridspec(4, 1, height_ratios=[3.0, 1.0, 3.0, 1.0],
                          hspace=0.55, left=0.25, right=0.98,
                          top=0.92, bottom=0.02)

    # Panel (a): Type A/B bar chart
    ax = fig.add_subplot(gs[0])
    y = np.arange(len(df))
    h = 0.35
    p1 = ax.barh(y + h / 2, df.u_A, h, color="#0072B2")
    p2 = ax.barh(y - h / 2, df.u_B, h, color="#D95319")
    ax.set_yticks(y)
    ax.set_yticklabels(df.descriptor)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.12 * max(df.u_A.max(), df.u_B.max()))
    ax.set_xlabel("standard uncertainty, nm")
    ax.set_title("(a) Uncertainty contributions, ball 1, session A4")

    # Legend row for panel (a), directly below it
    lega = fig.add_subplot(gs[1])
    lega.axis("off")
    lega.legend(handles=[p1, p2],
                labels=["Type A (revolutions)", "Type B (Monte Carlo)"],
                loc="lower center", ncol=2, frameon=False, fontsize=6.5,
                columnspacing=1.2, handlelength=1.4, labelspacing=0.3,
                borderaxespad=0.15)

    # Panel (b): kept revolutions
    axb = fig.add_subplot(gs[2])
    table = pd.read_csv(FOLDER / "profile_analysis.csv")
    sweeps = sorted(table["sweep_index"].unique())
    colors = ["#0072B2", "#D95319", "#009E73", "#CC79A7"]
    line_handles = []
    line_labels = []
    for s, color in zip(sweeps, colors):
        g = table[table.sweep_index == s]
        (handle,) = axb.plot(g["angle_deg"], g["smoothed_profile_nm"],
                             linewidth=0.7, alpha=0.8, color=color)
        line_handles.append(handle)
        line_labels.append(f"rev {int(s)}")
    axb.set_xlim(0, 362)
    axb.set_xlabel("surface angle, deg")
    axb.set_ylabel("profile height, nm")
    axb.set_title("(b) Kept revolutions of session A4 (after closure)")

    # Legend row for panel (b), directly below it
    legb = fig.add_subplot(gs[3])
    legb.axis("off")
    legb.legend(handles=line_handles, labels=line_labels,
                loc="lower center", ncol=4, frameon=False, fontsize=6.5,
                columnspacing=1.2, handlelength=1.4, labelspacing=0.3,
                borderaxespad=0.15)

    fig.savefig(OUT / "fig3_uncertainty.pdf", format="pdf")
    plt.close(fig)
    print("wrote fig3_uncertainty.pdf")


if __name__ == "__main__":
    make_uncertainty()
