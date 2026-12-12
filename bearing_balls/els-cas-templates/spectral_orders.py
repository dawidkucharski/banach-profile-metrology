"""Per-order spectral content and revolution-level reproducibility.

Uses the exact pipeline machinery (binned_sweep_mean, 0.5 deg) so the
order-summed energy closes against the published mean-profile RONq.

  - mean-profile coefficients c_k from mean_profile.csv (orders 2..160),
  - per-revolution coefficients from the pipeline-binned per-sweep profile,
  - coherent amplitude 2|c_k|, per-revolution scatter s_k,
    reproducibility rho_k = |mean(c_k)| / <|c_k|>,
  - band energies (2-8, 9-40, 41-160) for the text.

Outputs: spectral_orders.json / .txt and fig_spectral_orders.pdf.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
})

PROJECT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402

RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = Path(__file__).resolve().parent

SESSIONS = [
    ("A2", 1, "bearing_ball_1_waxed7_repeat_auto_h8_close"),
    ("A3", 1, "bearing_ball_1_waxed7_s3_auto_h8_close"),
    ("A4", 1, "bearing_ball_1_waxed7_s4_auto_h8_close"),
    ("A5", 1, "bearing_ball_1_waxed7_s5_auto_h8_close"),
    ("B1", 2, "bearing_ball_2_waxed7_auto_h8_close"),
    ("B2", 2, "bearing_ball_2_waxed7_s2_auto_h8_close"),
    ("B3", 2, "bearing_ball_2_waxed7_s3_auto_h8_close"),
    ("B4", 2, "bearing_ball_2_waxed7_s4_auto_h8_close"),
]

K_MAX = 160
COLORS = plt.rcParams["axes.prop_cycle"].by_key()["color"]


def fft_coeffs(x: np.ndarray, kmin: int = 2, kmax: int = K_MAX):
    x = np.asarray(x, dtype=np.float64)
    x = x - np.nanmean(x)
    c = np.fft.fft(x) / len(x)
    ks = np.arange(kmin, kmax + 1)
    return ks, c[ks]


def main() -> None:
    results, lines = {}, ["== PER-ORDER SPECTRAL CONTENT =="]
    for label, ball, folder_name in SESSIONS:
        folder = RES / folder_name
        table = pd.read_csv(folder / "profile_analysis.csv")
        sweeps = sorted(table["sweep_index"].unique())

        # per-revolution coefficients with the pipeline binning
        rev_c = []
        for s in sweeps:
            g = table[table.sweep_index == s]
            frame = pd.DataFrame({"angle_deg": g["angle_deg"],
                                  "sweep_index": g["sweep_index"],
                                  "smoothed_profile_nm": g["smoothed_profile_nm"]})
            _, prof = P.binned_sweep_mean(frame, "smoothed_profile_nm",
                                          bin_deg=0.5)
            ok = np.isfinite(prof)
            prof = np.interp(np.arange(len(prof)),
                             np.arange(len(prof))[ok], prof[ok])
            _, c = fft_coeffs(prof)
            rev_c.append(c)
        rev_c = np.vstack(rev_c)

        # mean-profile coefficients (published profile)
        mp = pd.read_csv(folder / "mean_profile.csv").iloc[:, 1].to_numpy(float)
        ks, cbar = fft_coeffs(mp)

        coherent = np.abs(cbar)                       # |mean-profile c_k|
        mean_amp = np.abs(rev_c).mean(axis=0)         # <|c_k|> over revolutions
        scatter = np.sqrt(np.sum(np.abs(rev_c - rev_c.mean(axis=0)) ** 2, axis=0)
                          / max(len(sweeps) - 1, 1))
        rho = coherent / np.where(mean_amp > 0, mean_amp, np.nan)

        rms_2_8 = float(np.sqrt(np.sum(2 * np.abs(cbar[0:7]) ** 2)))
        rms_9_40 = float(np.sqrt(np.sum(2 * np.abs(cbar[7:39]) ** 2)))
        rms_41_160 = float(np.sqrt(np.sum(2 * np.abs(cbar[39:]) ** 2)))
        ronq_mean = float(np.sqrt(np.mean((mp - np.mean(mp)) ** 2)))

        d = {"ks": ks.tolist(), "coherent_amp_nm": (2 * coherent).tolist(),
             "mean_amp_nm": (2 * mean_amp).tolist(),
             "scatter_nm": (2 * scatter).tolist(), "rho": rho.tolist(),
             "rms_orders_2_8_nm": round(rms_2_8, 2),
             "rms_orders_9_40_nm": round(rms_9_40, 2),
             "rms_orders_41_160_nm": round(rms_41_160, 2),
             "ronq_mean_nm": round(ronq_mean, 2), "n_revs": int(len(sweeps)),
             "label": label, "ball": ball}
        results[label] = d
        lines.append(
            f"  {label} (ball {ball}, {len(sweeps)} revs): RONq(mean)="
            f"{ronq_mean:.1f} nm; bands 2-8={rms_2_8:.2f} "
            f"9-40={rms_9_40:.2f} 41-160={rms_41_160:.2f} nm")
        for k in (9, 15, 20, 25, 30, 35, 40):
            i = k - 2
            lines.append(
                f"    k={k:2d}: amp(coh)={2 * coherent[i]:6.2f} nm  "
                f"amp(rev)={2 * mean_amp[i]:6.2f} nm  "
                f"s_k={2 * scatter[i]:6.2f} nm  rho={rho[i]:.2f}")

    (OUT / "spectral_orders.json").write_text(json.dumps(results, indent=2))
    (OUT / "spectral_orders.txt").write_text("\n".join(lines) + "\n")

    fig, axes = plt.subplots(2, 1, figsize=(6.8, 4.6), sharex=True)
    for i, (label, ball, folder_name) in enumerate(SESSIONS):
        d = results[label]
        ls = "-" if ball == 1 else "--"
        col = COLORS[i % len(COLORS)]
        axes[0].plot(d["ks"], d["coherent_amp_nm"], ls, color=col,
                     label=f"{label} (ball {ball})")
        axes[1].plot(d["ks"], d["rho"], ls, color=col)
    axes[0].set_ylabel("coherent amplitude\n$2|\\bar c_k|$ (nm)")
    axes[1].set_ylabel("reproducibility\n$\\rho_k=|\\bar c_k|/\\langle|c_k|\\rangle$")
    axes[1].set_xlabel("circular order $k$")
    axes[1].set_ylim(-0.05, 1.05)
    for ax in axes:
        ax.axvspan(2, 8, color="#d95319", alpha=0.16)
    axes[0].text(5.0, 0.96 * axes[0].get_ylim()[1],
                 "harmonic filter (orders 1\u20138 removed)",
                 fontsize=8, va="top", ha="left")
    for ax in axes:
        ax.grid(alpha=0.3, lw=0.4)
        ax.set_xlim(2, K_MAX)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center",
               bbox_to_anchor=(0.5, 0.005), ncol=4, fontsize=7,
               frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(OUT / "fig_spectral_orders.pdf")
    plt.close(fig)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
