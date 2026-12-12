"""Descriptor-based reconstruction of 3D form content from 2D equators.

1. Precomputed kernel K[k,l] = (l-k)!/(l+k)! P_l^k(0)^2.
2. Monte Carlo population (vectorised): synthetic forms with Gaussian
   degree spectra E_l = C l^-p (total content S_tot, slope p); per form
   N random equators; ISO and Banach descriptors (RONt, RONq=L2, Ra=L1,
   Linf, BV, W^{1,2}) of each equator.
3. Calibration: log-log regression of rotation-averaged descriptors on
   S_tot (slope, residual scatter = model uncertainty).
4. Real-data inversion: per-ball session-averaged descriptors inverted
   through the calibration; descriptor agreement = reconstruction
   consistency. Mean-profile descriptors are recomputed from each
   session's mean_profile.csv with the exact pipeline definitions.

Outputs: descriptor_reconstruction.json / .txt and
fig_descriptor_reconstruction.pdf
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import special

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
})

PROJECT = Path(__file__).resolve().parent.parent.parent
OUT = Path(__file__).resolve().parent
RES = PROJECT / "results" / "bearing_ball_profile_analysis"
RNG = np.random.default_rng(20261212)
L_MAX, K_MIN, NPTS = 40, 9, 720
KS = np.arange(K_MIN, L_MAX + 1)
DESCRIPTORS = ["RONt", "RONq", "Ra", "Linf", "BV", "W12"]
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


def build_kernel() -> np.ndarray:
    """K[i,j] for k = 9+i, l = 9+j (l >= k)."""
    n = L_MAX - K_MIN + 1
    K = np.zeros((n, n))
    for i, k in enumerate(KS):
        for j, l in enumerate(KS[i:], start=i):
            K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                       * float(special.lpmv(k, l, 0.0)) ** 2)
    return K


def profiles_from_coeffs(c: np.ndarray) -> np.ndarray:
    """(..., nk) complex c_k -> real 720-pt profiles (..., 720)."""
    spec = np.zeros(c.shape[:-1] + (NPTS,), dtype=complex)
    spec[..., K_MIN:L_MAX + 1] = c
    h = np.fft.irfft(spec, n=NPTS, axis=-1) * NPTS
    return h - h.mean(axis=-1, keepdims=True)


def descriptors_of(h: np.ndarray) -> np.ndarray:
    """Per-profile descriptors, shape (..., 6)."""
    ront = h.max(axis=-1) - h.min(axis=-1)
    ronq = np.sqrt(np.mean(h ** 2, axis=-1))
    ra = np.mean(np.abs(h), axis=-1)
    linf = np.max(np.abs(h), axis=-1)
    bv = np.sum(np.abs(np.diff(h, axis=-1)), axis=-1)
    grad = np.gradient(h, 0.5, axis=-1)
    w12 = np.sqrt(np.mean(h ** 2, axis=-1) + np.mean(grad ** 2, axis=-1))
    return np.stack([ront, ronq, ra, linf, bv, w12], axis=-1)


def main() -> None:
    t0 = time.time()
    res, lines = {}, ["== DESCRIPTOR-BASED 2D->3D RECONSTRUCTION =="]
    K = build_kernel()
    lp = KS ** (-1.0)  # placeholder, replaced per form

    # population (vectorised)
    M, N_EQ = 5000, 8
    s_tot = 10 ** RNG.uniform(1.0, 2.6, size=M)
    p_pop = RNG.uniform(2.0, 3.0, size=M)
    E = np.zeros((M, len(KS)))
    for l in range(len(KS)):
        E[:, l] = KS[l] ** (-p_pop)
    C = s_tot ** 2 / E.sum(axis=1)
    E = E * C[:, None]                                   # degree energies per form
    sig2 = E @ K.T                                        # (M, nk) c_k variances
    c = (RNG.standard_normal((M, N_EQ, len(KS)))
         + 1j * RNG.standard_normal((M, N_EQ, len(KS))))
    c *= np.sqrt(sig2[:, None, :] / 2.0)
    h = profiles_from_coeffs(c)                           # (M, N_EQ, 720)
    D = descriptors_of(h).mean(axis=1)                    # (M, 6)

    calib = {}
    for j, name in enumerate(DESCRIPTORS):
        slope, intercept = np.polyfit(np.log(s_tot), np.log(D[:, j]), 1)
        scatter = float(np.std(np.log(D[:, j])
                               - (intercept + slope * np.log(s_tot))))
        calib[name] = {"intercept": round(float(intercept), 4),
                       "slope": round(float(slope), 4),
                       "scatter_pct": round(100 * scatter, 1)}
        lines.append(f"  {name:5s}: logD = {intercept:.3f} + {slope:.3f} logS  "
                     f"(model scatter {100*scatter:.1f}%)")
    res["calibration"] = calib
    res["population"] = {"M": M, "N_eq": N_EQ,
                         "wall_s": round(time.time() - t0, 1)}

    # real data: mean-profile descriptors per session (pipeline definitions)
    real = {}
    for label, ball, folder_name in SESSIONS:
        mp = pd.read_csv(RES / folder_name / "mean_profile.csv").iloc[:, 1] \
            .to_numpy(float)
        mp = mp - mp.mean()
        grad = np.gradient(mp, 0.5)
        real[label] = {
            "RONt": float(mp.max() - mp.min()),
            "RONq": float(np.sqrt(np.mean(mp ** 2))),
            "Ra": float(np.mean(np.abs(mp))),
            "Linf": float(np.max(np.abs(mp))),
            "BV": float(np.sum(np.abs(np.diff(mp)))),
            "W12": float(np.sqrt(np.mean(mp ** 2) + np.mean(grad ** 2))),
            "ball": ball}

    inv = {}
    for ball in (1, 2):
        rows = {}
        for name in DESCRIPTORS:
            obs = float(np.mean([real[l][name] for l in real
                                 if real[l]["ball"] == ball]))
            a, b = calib[name]["intercept"], calib[name]["slope"]
            s_implied = float(np.exp((np.log(obs) - a) / b))
            rows[name] = {"observed": round(obs, 2),
                          "S_implied_nm": round(s_implied, 1)}
            lines.append(f"  ball {ball} {name:5s}: observed={obs:.1f} "
                         f"-> S_tot={s_implied:.0f} nm")
        inv[str(ball)] = rows
        vals = np.array([rows[d]["S_implied_nm"] for d in DESCRIPTORS])
        lines.append(f"  ball {ball}: descriptor-implied S_tot median="
                     f"{np.median(vals):.0f} nm, range "
                     f"{vals.min():.0f}-{vals.max():.0f} nm")
    res["inversion"] = inv

    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    x = np.arange(len(DESCRIPTORS))
    for bi, (ball, col) in enumerate([(1, "#0072B2"), (2, "#d95319")]):
        vals = [inv[str(ball)][d]["S_implied_nm"] for d in DESCRIPTORS]
        ax.plot(x + (bi - 0.5) * 0.18, vals, "o", ms=6, color=col,
                label=f"ball {ball}")
    ax.set_xticks(x)
    ax.set_xticklabels(DESCRIPTORS)
    ax.set_ylabel("implied $S_{\\mathrm{tot}}$ (nm)")
    ax.grid(alpha=0.3, lw=0.4)
    ax.legend(frameon=True, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_descriptor_reconstruction.pdf")
    plt.close(fig)

    (OUT / "descriptor_reconstruction.json").write_text(
        json.dumps(res, indent=2))
    (OUT / "descriptor_reconstruction.txt").write_text(
        "\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"total wall {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
