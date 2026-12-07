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
import session_labels as SL  # noqa: E402

OUT = Path(__file__).resolve().parent
matplotlib.rcParams.update({"font.size": 8, "axes.titlesize": 8.5,
                            "axes.labelsize": 8, "legend.fontsize": 7})


def _mean_profile(folder: Path, col: str = "smoothed_profile_nm"):
    table = pd.read_csv(folder / "profile_analysis.csv")
    angle, mean = P.binned_sweep_mean(table, col, bin_deg=0.5)
    return angle, mean - np.nanmean(mean)


def make_harmonics() -> None:
    """Effect of orbit-shape harmonic removal on the A4 mean profile."""
    base = PROJECT / "results/bearing_ball_profile_analysis"
    a1, m1 = _mean_profile(base / "bearing_ball_1_waxed7_s4_auto_h1_close")
    a8, m8 = _mean_profile(base / "bearing_ball_1_waxed7_s4_auto_h8_close")
    ront = lambda m: np.nanmax(m) - np.nanmin(m)
    ronq = lambda m: np.sqrt(np.nanmean(m**2))
    fig, axes = plt.subplots(2, 1, figsize=(4.8, 2.8), sharex=True)
    axes[0].plot(a1, m1, linewidth=1.0, color="#0072B2")
    axes[0].set_ylabel("height, nm")
    axes[0].set_title("(a) LSC-centred mean profile (first harmonic removed)")
    axes[0].text(0.97, 0.90,
                 f"RONt = {ront(m1):.0f} nm, RONq = {ronq(m1):.0f} nm",
                 transform=axes[0].transAxes, fontsize=8,
                 horizontalalignment="right", verticalalignment="top",
                 bbox=dict(facecolor="white", edgecolor="none", alpha=0.85))
    axes[1].plot(a8, m8, linewidth=1.0, color="#D95319")
    axes[1].set_ylabel("height, nm")
    axes[1].set_xlabel("surface angle, deg")
    axes[1].set_title("(b) After removal of harmonics n = 2..8")
    axes[1].text(0.97, 0.90,
                 f"RONt = {ront(m8):.0f} nm, RONq = {ronq(m8):.0f} nm",
                 transform=axes[1].transAxes, fontsize=8,
                 horizontalalignment="right", verticalalignment="top",
                 bbox=dict(facecolor="white", edgecolor="none", alpha=0.85))
    fig.tight_layout()
    fig.savefig(OUT / "fig3_harmonics.pdf", format="pdf")
    plt.close(fig)
    print("wrote fig3_harmonics.pdf")


def make_sessions() -> None:
    """Session scatter of the mean-profile descriptors for both balls.

    Session assignment uses the canonical (ball, session) -> label mapping in
    scripts/session_labels.py; every session row must resolve to a known
    paper label (unknown pairs raise KeyError instead of being mislabelled).
    """
    summary = pd.read_csv(PROJECT / "results/bearing_ball_profile_analysis/balls_summary.csv")
    sub = summary[summary.variant.str.endswith("auto_h8_close")].copy()
    sub = SL.label_sessions(sub)
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 2.8))
    descriptors = [
        ("mean_profile_roundness_RONt_nm", "mean RONt, nm"),
        ("mean_profile_roundness_RONq_nm", "mean RONq, nm"),
        ("mean_profile_Ra_nm", "mean Ra, nm"),
    ]
    for ax, (key, ylabel) in zip(axes, descriptors):
        for ball, marker in ((1, "o"), (2, "s")):
            data = sub[sub.ball == ball]
            ax.plot(data["pos"], data[key], marker=marker, linestyle="none",
                    color=f"C{ball - 1}", label=f"ball {ball}")
            ax.axhline(data[key].mean(), color=f"C{ball - 1}", linestyle="--", linewidth=0.8)
        ax.set_xticks(range(4))
        ax.set_xticklabels(SL.X_TICK_LABELS)
        ax.set_xlabel("session")
        ax.set_ylabel(ylabel)
        ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "fig4_sessions.pdf", format="pdf")
    plt.close(fig)
    print("wrote fig4_sessions.pdf")


if __name__ == "__main__":
    make_harmonics()
    make_sessions()
    print("figures written to", OUT)
