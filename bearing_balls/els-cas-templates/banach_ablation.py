"""Banach descriptor ablation (reviewer Major comment 8): M1-M5.

Does the gradient-sensitive descriptor set improve estimation of the
observable-band RMS S_obs relative to amplitude descriptors?

Models:
  M1  RONq only
  M2  amplitude descriptors (RONt, RONq, Ra, Linf)
  M3  gradient descriptors (BV, W12)
  M4  combined (M2 + M3)
  M5  full circular-order spectrum (Ridge on log energies)

Training: power-law Gaussian population (p in 1.5..3, S in 10..400 nm,
M=4000 forms, N=8 equators each).
Validation: independent populations (PL35, BRK, LOW, HIGH, SD20, PEAK,
CAP) with known S_obs; clean and with per-order measurement noise
(measured scatter profile from session A4).

Outputs: banach_ablation.json / .txt, fig_ablation.pdf
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy import special

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
})

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261213)
L_MIN, L_MAX, K_MIN, NPTS = 9, 40, 9, 720
LS = np.arange(L_MIN, L_MAX + 1)
NK = len(LS)
W = None


def kernel() -> np.ndarray:
    K = np.zeros((NK, NK))
    for i, k in enumerate(LS):
        for j, l in enumerate(LS[i:], start=i):
            K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                       * float(special.lpmv(k, l, 0.0)) ** 2)
    return K


K = kernel()


def w_of(E: dict) -> float:
    return float(2 * K.sum(axis=0) @ np.array([E[int(l)] for l in LS]))


def descriptors_of(c: np.ndarray, noise: np.ndarray | None = None) -> np.ndarray:
    """Per-equator descriptor vector from complex coefficients (N, NK)."""
    n = c.shape[0]
    spec = np.zeros((n, NPTS), dtype=complex)
    spec[:, L_MIN:L_MAX + 1] = c
    if noise is not None:
        spec[:, L_MIN:L_MAX + 1] += noise[None, :]
    h = np.fft.irfft(spec, n=NPTS, axis=-1) * NPTS
    h -= h.mean(axis=-1, keepdims=True)
    ront = h.max(-1) - h.min(-1)
    ronq = np.sqrt(np.mean(h ** 2, axis=-1))
    ra = np.mean(np.abs(h), axis=-1)
    linf = np.max(np.abs(h), axis=-1)
    bv = np.sum(np.abs(np.diff(h, axis=-1)), axis=-1)
    grad = np.gradient(h, 0.5, axis=-1)
    w12 = np.sqrt(np.mean(h ** 2, axis=-1) + np.mean(grad ** 2, axis=-1))
    return np.stack([ront, ronq, ra, linf, bv, w12], axis=-1)


FEATURES = {
    "M1": [1],                     # RONq
    "M2": [0, 1, 2, 3],            # amplitude descriptors
    "M3": [4, 5],                  # gradient descriptors
    "M4": [0, 1, 2, 3, 4, 5],
}


def train_m1_m4() -> dict:
    M = 4000
    s_tot = 10 ** RNG.uniform(1.0, 2.6, size=M)
    p_pop = RNG.uniform(1.5, 3.0, size=M)
    E = LS[None, :] ** (-p_pop[:, None])
    C = s_tot ** 2 / E.sum(axis=1)
    E = E * C[:, None]
    sig2 = E @ K.T
    c = (RNG.standard_normal((M, 8, NK)) + 1j * RNG.standard_normal((M, 8, NK)))
    c *= np.sqrt(sig2[:, None, :] / 2.0)
    D = descriptors_of(c.reshape(M * 8, NK)).reshape(M, 8, 6).mean(axis=1)
    s_obs = np.sqrt(np.array([w_of({int(l): v for l, v in zip(LS, Et)})
                              for Et in E]))
    cal = {}
    for name, idx in FEATURES.items():
        X = np.log(D[:, idx])
        slope, intercept = np.polyfit(np.log(s_obs), X.mean(axis=1), 1)
        cal[name] = (float(intercept), float(slope))
    return cal, (s_obs, D)


def validation(name: str, cal: dict, noise_sd: np.ndarray | None) -> dict:
    """Returns per-model relative RMSE of S_obs on one validation pop."""
    from validation_populations import spectrum, draw_axisym_equators, \
        sigma_k2_isotropic, sigma_k2_aniso  # reuse population definitions
    E, mode = spectrum(name)
    Et = np.array([E[int(l)] for l in LS])
    s_obs_true = math.sqrt(w_of(E))
    N, reps = 16, 50
    out = {}
    for model, (a, b) in cal.items():
        preds = []
        for _ in range(reps):
            if mode == "axisym":
                c = draw_axisym_equators(E, N, RNG)
            else:
                sig2 = sigma_k2_aniso(E) if mode == "aniso" \
                    else sigma_k2_isotropic(E)
                c = (RNG.standard_normal((N, NK))
                     + 1j * RNG.standard_normal((N, NK)))
                c *= np.sqrt(sig2[None, :] / 2.0)
            D = descriptors_of(c, noise_sd).mean(axis=0)
            x = np.log(D[np.array(FEATURES[model])])
            preds.append(math.exp((x.mean() - a) / b))
        preds = np.array(preds)
        out[model] = float(np.sqrt(np.mean((preds - s_obs_true) ** 2))
                           / s_obs_true)
    # M5: full-spectrum Ridge on log energies
    from validation_populations import recover
    if mode == "axisym":
        c = draw_axisym_equators(E, 128, RNG)
    else:
        sig2 = sigma_k2_aniso(E) if mode == "aniso" else sigma_k2_isotropic(E)
        c = (RNG.standard_normal((128, NK)) + 1j * RNG.standard_normal((128, NK)))
        c *= np.sqrt(sig2[None, :] / 2.0)
    if noise_sd is not None:
        c = c + (RNG.standard_normal(c.shape) + 1j * RNG.standard_normal(c.shape)) \
            * (noise_sd[None, :] / math.sqrt(2))
    e = (2 * np.abs(c) ** 2).mean(0) / 2.0
    Erec = recover(e)
    out["M5"] = float(np.linalg.norm(Erec - Et) / np.linalg.norm(Et))
    return out


def main() -> None:
    res, lines = {}, ["== BANACH DESCRIPTOR ABLATION =="]
    cal, (s_obs, D) = train_m1_m4()
    # measured per-order noise (A4 revolution scatter)
    spec = json.loads((OUT / "spectral_orders.json").read_text())
    noise_amp = np.array(spec["A4"]["scatter_nm"])[L_MIN - 2:L_MAX - 1] / 2.0
    pops = ["PL35", "BRK", "LOW", "HIGH", "SD20", "PEAK", "CAP"]
    fig, ax = plt.subplots(figsize=(6.8, 2.8))
    models = ["M1", "M2", "M3", "M4", "M5"]
    width = 0.16
    for j, (clean, tag) in enumerate([(True, "clean"), (False, "noisy")]):
        noise = None if clean else (RNG.normal(
            0, 1, (NK,)) + 1j * RNG.normal(0, 1, (NK,))) \
            * (noise_amp / math.sqrt(2))
        errs = {m: [] for m in models}
        for name in pops:
            v = validation(name, cal, noise)
            for m in models:
                errs[m].append(v.get(m, math.nan))
        for i, m in enumerate(models):
            vals = np.array(errs[m])
            ax.bar(np.arange(len(pops)) + (i - 2.5 + j * 0.5) * width,
                   vals, width, label=f"{m} ({tag})", alpha=0.85)
            lines.append(f"  {tag:5s} {m}: mean rel RMSE "
                         f"{np.nanmean(vals):.2%}")
    ax.set_xticks(np.arange(len(pops)))
    ax.set_xticklabels(pops)
    ax.set_ylabel("relative RMSE of $S_{\\mathrm{obs}}$")
    ax.set_yscale("log")
    ax.grid(alpha=0.3, lw=0.4, axis="y", which="both")
    ax.legend(ncol=5, fontsize=6, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "fig_ablation.pdf")
    plt.close(fig)

    res["calibration"] = {m: {"intercept": round(a, 4), "slope": round(b, 4)}
                          for m, (a, b) in cal.items()}
    (OUT / "banach_ablation.json").write_text(json.dumps(res, indent=2))
    (OUT / "banach_ablation.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
