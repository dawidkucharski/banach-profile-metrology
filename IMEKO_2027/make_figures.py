"""Generate compact publication figures for the IMEKO 2027 extended abstract."""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402

OUT = Path(__file__).resolve().parent
matplotlib.rcParams.update({"font.size": 9, "axes.titlesize": 9,
                            "axes.labelsize": 9, "legend.fontsize": 8})


def make_polar() -> None:
    """Column-width polar of the revolution-averaged profile, session A4."""
    folder = PROJECT / "results/bearing_ball_profile_analysis/bearing_ball_1_waxed7_s4_auto_h8_close"
    table = pd.read_csv(folder / "profile_analysis.csv")
    fig, ax = plt.subplots(1, 1, figsize=(5.2, 5.2), subplot_kw={"projection": "polar"})
    stacks = []
    for _, group in table.groupby("sweep_index"):
        angle, values = P.bin_sweep_by_angle(
            group["angle_deg"].to_numpy(dtype=np.float64),
            group["smoothed_profile_nm"].to_numpy(dtype=np.float64), bin_deg=0.5)
        stacks.append(values)
    stack = np.vstack(stacks)
    mean = P._column_nanmean(stack)
    std = P._column_nanstd(stack)
    ref = 3000.0
    theta = np.deg2rad(angle)
    ax.plot(theta, ref + mean, linewidth=1.4, color="#0072B2")
    ax.plot(theta, ref + mean + std, linestyle=(0, (3, 3)), linewidth=0.7,
            color="#0072B2", alpha=0.6)
    ax.plot(theta, ref + mean - std, linestyle=(0, (3, 3)), linewidth=0.7,
            color="#0072B2", alpha=0.6)
    ax.axhline(ref, color="#D62728", linewidth=1.0, alpha=0.8)
    ax.set_title("Revolution-averaged profile, ball 1, session A4\n"
                 "(LSC-centred; dashed: \u00b11\u03c3 across revolutions)", fontsize=9)
    ax.text(np.deg2rad(0), ax.get_rmax() * 1.12, "radius, nm", fontsize=8,
            ha="left", va="center", color="#333333")
    fig.savefig(OUT / "fig1_polar.pdf", format="pdf")
    plt.close(fig)


def make_sessions() -> None:
    """Session scatter of the mean-profile descriptors for both balls."""
    summary = pd.read_csv(PROJECT / "results/bearing_ball_profile_analysis/balls_summary.csv")
    sub = summary[summary.variant.str.endswith("auto_h8_close")].copy()
    sub["session_idx"] = sub.groupby("ball").cumcount() + 1
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2))
    descriptors = [
        ("mean_profile_roundness_RONt_nm", "mean RONt, nm"),
        ("mean_profile_roundness_RONq_nm", "mean RONq, nm"),
        ("mean_profile_Ra_nm", "mean Ra, nm"),
    ]
    for ax, (key, ylabel) in zip(axes, descriptors):
        for ball, marker in ((1, "o"), (2, "s")):
            data = sub[sub.ball == ball]
            ax.plot(data.session_idx, data[key], marker=marker, linestyle="none",
                    label=f"ball {ball}")
            ax.axhline(data[key].mean(), color=f"C{ball - 1}", linestyle="--", linewidth=0.8)
        ax.set_xlabel("session number")
        ax.set_ylabel(ylabel)
        ax.legend()
    fig.suptitle("Between-session repeatability of the revolution-averaged descriptors "
                 "(density-based sweep selection; sessions A1, A2, A3, A4 / B1, B2, B3)")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_sessions.pdf", format="pdf")
    plt.close(fig)


if __name__ == "__main__":
    make_polar()
    make_sessions()
    print("figures written to", OUT)
