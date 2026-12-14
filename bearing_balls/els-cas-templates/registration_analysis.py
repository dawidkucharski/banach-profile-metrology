"""Phase C: revolution-level registration and coherent-power analysis.

For every retained session, computes per-order coherent/incoherent power

    P_k^coh = 2 |(1/M) sum_r c_rk|^2 ,   P_k^inc = (2/M) sum_r |c_rk|^2 ,
    eta_k   = P_k^coh / P_k^inc ,

before and after registering each revolution to the session mean by an
angular shift estimated on spectral band A (orders 9-40) and validated
on the held-out band B (orders 41-160). Also quantifies:

  - whether a single rigid shift explains the Fourier phase structure
    (per-order circular phase scatter before/after registration),
  - coherent cancellation: Q_8 of the revolution-averaged profile
    relative to the mean per-revolution spectral energy,
  - dispersion of estimated shifts vs goodness of registration.

Inputs: data/<session>/profile_analysis.csv (smoothed_profile_nm).
Outputs: registration_analysis.json/.txt, fig_registration.pdf
"""

from __future__ import annotations

import argparse
import json
import math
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

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUTDIR = HERE / "registration"

SESSIONS = [
    ("A2", "bearing_ball_1_waxed7_repeat", 1),
    ("A3", "bearing_ball_1_waxed7_s3", 1),
    ("A4", "bearing_ball_1_waxed7_s4", 1),
    ("A5", "bearing_ball_1_waxed7_s5", 1),
    ("B1", "bearing_ball_2_waxed7", 2),
    ("B2", "bearing_ball_2_waxed7_s2", 2),
    ("B3", "bearing_ball_2_waxed7_s3", 2),
    ("B4", "bearing_ball_2_waxed7_s4", 2),
]

NBINS = 720                      # 0.5 deg bins
BAND_A = (9, 40)
BAND_B = (41, 160)
K_MAX = 160


def bin_sweep(g: pd.DataFrame) -> np.ndarray:
    """0.5-deg binned, mean-removed smoothed profile of one sweep."""
    idx = np.digitize(g["angle_deg"], np.arange(0.0, 360.001, 0.5)) - 1
    vals = g.groupby(idx)["smoothed_profile_nm"].mean()
    prof = np.full(NBINS, np.nan)
    prof[vals.index] = vals.values
    ok = np.isfinite(prof)
    if not ok.all():
        prof = np.interp(np.arange(NBINS), np.arange(NBINS)[ok], prof[ok])
    return prof - np.nanmean(prof)


def fft_orders(profiles: np.ndarray) -> np.ndarray:
    """Complex circular coefficients c_rk, orders 1..K_MAX (mean removed)."""
    spec = np.fft.rfft(profiles, axis=1) / NBINS
    return spec[:, 1:K_MAX + 1]


def band_limited(profiles: np.ndarray, klo: int, khi: int) -> np.ndarray:
    spec = np.fft.rfft(profiles, axis=1)
    n = spec.shape[1]
    spec2 = np.zeros_like(spec)
    spec2[:, klo:khi + 1] = spec[:, klo:khi + 1]
    return np.fft.irfft(spec2, n=NBINS, axis=1)


def best_shift(x: np.ndarray, ref: np.ndarray) -> int:
    """Circular shift (in bins) maximising correlation with ref."""
    fx = np.fft.rfft(x)
    fr = np.conj(np.fft.rfft(ref))
    corr = np.fft.irfft(fx * fr, n=NBINS)
    return int(np.argmax(corr)) % NBINS


def powers(c: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """P_coh, P_inc, eta per order."""
    m = c.shape[0]
    coh = 2.0 * np.abs(c.mean(axis=0)) ** 2
    inc = (2.0 / m) * np.sum(np.abs(c) ** 2, axis=0)
    eta = np.divide(coh, inc, out=np.ones_like(coh),
                    where=inc > 1e-30)
    return coh, inc, eta


def phase_scatter(c: np.ndarray, k: int) -> float:
    z = c[:, k - 1]
    if np.all(np.abs(z) < 1e-12):
        return float("nan")
    u = z / np.abs(z)
    r = abs(u.mean())
    return float(np.degrees(np.sqrt(max(-2.0 * math.log(max(r, 1e-12)), 0.0))))


def session_job(args: tuple) -> dict:
    label, folder_name, ball = args
    t = pd.read_csv(DATA / folder_name / "profile_analysis.csv",
                    usecols=["angle_deg", "sweep_index", "smoothed_profile_nm"])
    profs = np.vstack([bin_sweep(g) for _, g in t.groupby("sweep_index")])
    M = profs.shape[0]
    c_raw = fft_orders(profs)

    # register each sweep to the mean of the others using band A
    shifts = np.zeros(M, dtype=int)
    for r in range(M):
        ref = np.mean(profs[np.arange(M) != r], axis=0)
        shifts[r] = best_shift(band_limited(profs[r:r + 1], *BAND_A)[0],
                               band_limited(ref[None, :], *BAND_A)[0])
    profs_reg = np.empty_like(profs)
    for r in range(M):
        profs_reg[r] = np.roll(profs[r], shifts[r])
    c_reg = fft_orders(profs_reg)

    def band_stats(c: np.ndarray, klo: int, khi: int) -> dict:
        coh, inc, eta = powers(c)
        sl = slice(klo - 1, khi)
        pcoh = float(coh[sl].sum())
        pinc = float(inc[sl].sum())
        return {"P_coh": round(pcoh, 2), "P_inc": round(pinc, 2),
                "eta": round(pcoh / pinc, 4) if pinc > 1e-12 else None,
                "eta_mean_k": round(float(np.nanmean(eta[sl])), 4)}

    q_coh = float((2.0 * np.abs(c_raw.mean(axis=0)[8:]) ** 2).sum())      # orders 9..160
    q_inc = float((2.0 / M) * np.sum(np.abs(c_raw[:, 8:]) ** 2))
    out = {
        "session": label, "ball": ball, "n_revs": M,
        "band_A_9_40_before": band_stats(c_raw, *BAND_A),
        "band_A_9_40_after": band_stats(c_reg, *BAND_A),
        "band_B_41_160_before": band_stats(c_raw, *BAND_B),
        "band_B_41_160_after": band_stats(c_reg, *BAND_B),
        "Q8_coherent_nm2": round(q_coh, 1),
        "Q8_incoherent_nm2": round(q_inc, 1),
        "coherent_fraction": round(q_coh / q_inc, 4) if q_inc > 1e-12 else None,
        "shift_deg": [round(float(s) * 0.5, 1) for s in shifts],
        "shift_mean_deg": round(float(np.mean(shifts)) * 0.5, 1),
        "shift_sd_deg": round(float(np.std(shifts)) * 0.5, 1),
        "phase_scatter_deg_k10_before": round(phase_scatter(c_raw, 10), 1),
        "phase_scatter_deg_k10_after": round(phase_scatter(c_reg, 10), 1),
        "phase_scatter_deg_k30_before": round(phase_scatter(c_raw, 30), 1),
        "phase_scatter_deg_k30_after": round(phase_scatter(c_reg, 30), 1),
    }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    OUTDIR.mkdir(exist_ok=True)
    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        rows = pool.map(session_job, SESSIONS)
    rows.sort(key=lambda r: r["session"])
    lines = ["== REGISTRATION AND COHERENT POWER ==",
             "band A = orders 9-40 (shift estimation), band B = orders "
             "41-160 (held-out validation); eta = P_coh/P_inc"]
    for r in rows:
        lines.append(
            f"  {r['session']} ({r['n_revs']} revs): eta_A "
            f"{r['band_A_9_40_before']['eta']} -> "
            f"{r['band_A_9_40_after']['eta']}; eta_B "
            f"{r['band_B_41_160_before']['eta']} -> "
            f"{r['band_B_41_160_after']['eta']}; shift sd "
            f"{r['shift_sd_deg']} deg; coherent Q8 fraction "
            f"{r['coherent_fraction']}")
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.0))
    for r in rows:
        axes[0].bar([rows.index(r)], r["Q8_coherent_nm2"], color="tab:blue",
                    label="coherent" if rows.index(r) == 0 else None)
        axes[0].bar([rows.index(r)], r["Q8_incoherent_nm2"], alpha=0.45,
                    color="tab:orange",
                    label="incoherent" if rows.index(r) == 0 else None)
    axes[0].set_xticks(range(len(rows)))
    axes[0].set_xticklabels([r["session"] for r in rows])
    axes[0].set_ylabel("$Q_8$ (nm$^2$)")
    axes[0].legend(frameon=False, fontsize=7)
    for r in rows:
        b = r["band_A_9_40_before"]; a = r["band_A_9_40_after"]
        axes[1].plot([0, 1], [b["eta"], a["eta"]], "o-", ms=3, lw=0.8)
    axes[1].set_xticks([0, 1]); axes[1].set_xticklabels(["before", "after"])
    axes[1].set_ylabel("$\\eta$ band A")
    fig.tight_layout()
    fig.savefig(OUTDIR / "fig_registration.pdf")
    plt.close(fig)
    (OUTDIR / "registration_analysis.json").write_text(json.dumps(rows, indent=2))
    (OUTDIR / "registration_analysis.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
