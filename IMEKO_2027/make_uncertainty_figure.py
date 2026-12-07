"""Compact two-panel figure: uncertainty contributions and revolution scatter (A4)."""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
    fig, axes = plt.subplots(2, 1, figsize=(4.4, 3.8))
    ax = axes[0]
    y = np.arange(len(df))
    h = 0.35
    ax.barh(y + h / 2, df.u_A, h, label="Type A (revolutions)", color="#0072B2")
    ax.barh(y - h / 2, df.u_B, h, label="Type B (Monte Carlo)", color="#D95319")
    ax.set_yticks(y)
    ax.set_yticklabels(df.descriptor)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.12 * max(df.u_A.max(), df.u_B.max()))
    ax.set_xlabel("standard uncertainty, nm")
    ax.set_title("(a) Uncertainty contributions, ball 1, session A4\n"
                 "(revolution-averaged descriptors)")

    table = pd.read_csv(FOLDER / "profile_analysis.csv")
    ax = axes[1]
    sweeps = sorted(table["sweep_index"].unique())
    colors = ["#0072B2", "#D95319", "#009E73", "#CC79A7"]
    line_handles = []
    for s, color in zip(sweeps, colors):
        g = table[table.sweep_index == s]
        (handle,) = ax.plot(g["angle_deg"], g["smoothed_profile_nm"],
                            linewidth=0.7, alpha=0.8, color=color,
                            label=f"rev {int(s)}")
        line_handles.append(handle)
    ax.set_xlim(0, 362)
    ax.set_xlabel("surface angle, deg")
    ax.set_ylabel("profile height, nm")
    ax.set_title("(b) Kept revolutions of session A4 (after closure)")
    bar_handles = axes[0].containers[0], axes[0].containers[1]
    fig.legend(handles=list(bar_handles),
               loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=2,
               frameon=False, fontsize=6.5, columnspacing=1.2,
               handlelength=1.4)
    fig.legend(handles=line_handles,
               loc="lower center", bbox_to_anchor=(0.5, -0.14), ncol=4,
               frameon=False, fontsize=6.5, columnspacing=1.2,
               handlelength=1.4)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_uncertainty.pdf", format="pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote fig3_uncertainty.pdf")


if __name__ == "__main__":
    make_uncertainty()
