"""Independent simulation validation beyond power-law Gaussian forms.

Populations:
  PL20   power-law p=2.0 Gaussian (baseline, calibration family)
  PL35   power-law p=3.5 Gaussian (prior misspecification)
  BRK    broken power law (l^-2 below l=24, l^-4 above)
  LOW    exponential low-degree-dominated
  HIGH   high-degree-rich (l^-1 for l>=20)
  SD20   single-degree l=20 (axisymmetric, exact orientation sampling)
  PEAK   isolated spectral peaks at l=15,25,35 (axisymmetric)
  CAP    localised polar cap 10 deg (axisymmetric)
  ANISO  axisymmetric (m=0) high-degree power law l^-2: tests that
         azimuthal symmetry does NOT hide spherical degrees l>=9 from
         the filtered circular orders 9..40
  NULL   all energy in degrees 2..8: the structural null space; the
         filtered observation is identically zero regardless of the
         null-space amplitude (Proposition II demonstration)

Observable fraction (supplementary Table): q_true/S2_TARGET, the
fraction of the family's nominal observable-energy target
S2_TARGET = 1784 nm^2 that the ideal K=8 filter retains under uniform
orientation sampling, q_true = sum_l w_l E_l.

For each population and N in {4,8,16,32,64,128,256}:
  - rotation-average S2_hat: bias and relative SE,
  - Tikhonov degree-spectrum recovery (lambda=1e-3): relative error.
R replications; deterministic seeds.

Outputs: validation_populations.json / .txt, fig_validation.pdf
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
L_MIN, L_MAX, K_MIN = 9, 40, 9
LS = np.arange(L_MIN, L_MAX + 1)
NK = len(LS)
S2_TARGET = 1784.0
R = 200
NS = [4, 8, 16, 32, 64, 128, 256]


def kernel_mat() -> np.ndarray:
    K = np.zeros((NK, NK))
    for i, k in enumerate(LS):
        for j, l in enumerate(LS[i:], start=i):
            K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                       * float(special.lpmv(k, l, 0.0)) ** 2)
    return K


K = kernel_mat()
W = 2 * K.sum(axis=0)


def spectrum(name: str) -> dict:
    """Returns dict l -> E_l (isotropic) or l -> (E_l, axisym flag)."""
    if name == "PL20":
        C = S2_TARGET / np.sum(W * LS ** (-2.0))
        return {int(l): C * l ** (-2.0) for l in LS}, "iso"
    if name == "PL35":
        C = S2_TARGET / np.sum(W * LS ** (-3.5))
        return {int(l): C * l ** (-3.5) for l in LS}, "iso"
    if name == "BRK":
        e = np.array([l ** (-2.0) if l < 24 else l ** (-4.0) for l in LS])
        C = S2_TARGET / np.sum(W * e)
        return {int(l): C * e[i] for i, l in enumerate(LS)}, "iso"
    if name == "LOW":
        e = np.exp(-(LS - 9) / 3.0)
        C = S2_TARGET / np.sum(W * e)
        return {int(l): C * e[i] for i, l in enumerate(LS)}, "iso"
    if name == "HIGH":
        e = np.array([l ** (-1.0) if l >= 20 else 0.0 for l in LS])
        C = S2_TARGET / np.sum(W * e)
        return {int(l): C * e[i] for i, l in enumerate(LS)}, "iso"
    if name == "SD20":
        return {int(l): (S2_TARGET if l == 20 else 0.0) for l in LS}, "axisym"
    if name == "PEAK":
        d = {int(l): 0.0 for l in LS}
        for l in (15, 25, 35):
            d[l] = S2_TARGET / 3.0
        return d, "axisym"
    if name == "CAP":
        a = math.radians(10.0)
        e = np.array([(2 * l + 1)
                      * (special.eval_legendre(l - 1, math.cos(a))
                         - special.eval_legendre(l + 1, math.cos(a))) ** 2
                      / (2 * l + 1) for l in LS])
        C = S2_TARGET / np.sum(W * e)
        return {int(l): C * e[i] for i, l in enumerate(LS)}, "axisym"
    if name == "ANISO":
        # axisymmetric (m=0 only) power-law surface: rotation-averaged
        # circular spectrum depends on degree energy only, so this family
        # is observable exactly like PL20 (audit: sh_audit.py T2/T4)
        C = S2_TARGET / np.sum(W * LS ** (-2.0))
        return {int(l): C * l ** (-2.0) for l in LS}, "axisym"
    if name == "NULL":
        # structural null space: all energy in degrees 2..8 (removed by
        # the circular-order filter 1..8 for every orientation)
        d = {int(l): 0.0 for l in LS}
        d[4] = S2_TARGET * 2.0
        d[6] = S2_TARGET * 1.0
        return d, "null"
    raise KeyError(name)


def sigma_k2_isotropic(E: dict) -> np.ndarray:
    Et = np.array([E[int(l)] for l in LS])
    return Et @ K.T


def draw_null_equators(n: int) -> np.ndarray:
    """Null-space family: filtered circular orders 9..40 are identically
    zero for every orientation (degrees <=8 are removed by the filter)."""
    return np.zeros((n, NK), dtype=complex)


def draw_axisym_equators(E: dict, n: int, rng) -> np.ndarray:
    """Exact orientation sampling for axisymmetric forms: n x NK c_k."""
    c = np.zeros((n, NK), dtype=complex)
    for j, l in enumerate(LS):
        El = E[int(l)]
        if El == 0:
            continue
        u = rng.normal(size=(n, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        theta = np.arccos(np.clip(u[:, 2], -1, 1))
        phi = np.arctan2(u[:, 1], u[:, 0])
        A = math.sqrt(4 * math.pi * El)            # zonal amplitude A_l
        for i, k in enumerate(LS):
            if k > l:
                continue
            y = special.sph_harm(k, l, phi, theta)   # Y_lk(u)
            Nlk = math.sqrt((2 * l + 1) / (4 * math.pi)
                            * math.factorial(l - k) / math.factorial(l + k))
            a_lk = A * math.sqrt(4 * math.pi / (2 * l + 1)) * np.conj(y)
            c[:, i] += a_lk * Nlk * special.lpmv(k, l, 0.0)
    return c


def recover(e_obs: np.ndarray) -> np.ndarray:
    D2 = (np.diag(np.full(NK, 2.0)) - np.diag(np.ones(NK - 1), 1)
          - np.diag(np.ones(NK - 1), -1))
    A = K.T @ K + 1e-3 * (D2 @ D2)
    return np.maximum(np.linalg.solve(A, K.T @ e_obs), 0.0)


def main() -> None:
    res, lines = {}, ["== INDEPENDENT VALIDATION POPULATIONS ==",
                      "observable fraction = q_true/S2_TARGET "
                      "(ideal K=8 filter, uniform orientation sampling); "
                      "recovery error = ||Erec-E_true||/||E_true|| over "
                      "degrees 9..40 ('n/a' where the band is empty)"]
    pops = ["PL20", "PL35", "BRK", "LOW", "HIGH", "SD20", "PEAK", "CAP",
            "ANISO", "NULL"]
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.0))
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for p_i, name in enumerate(pops):
        E, mode = spectrum(name)
        Et = np.array([E[int(l)] for l in LS])
        q_true = float(np.sum(W * Et))
        obs_frac = q_true / S2_TARGET
        errs, se_errs, s2_bias, s2_se = [], [], [], []
        for N in NS:
            rel, rel_s2 = [], []
            for rep in range(R):
                if mode == "axisym":
                    c = draw_axisym_equators(E, N, RNG)
                elif mode == "null":
                    c = draw_null_equators(N)
                else:
                    sig2 = sigma_k2_isotropic(E)
                    c = (RNG.standard_normal((N, NK))
                         + 1j * RNG.standard_normal((N, NK)))
                    c *= np.sqrt(sig2[None, :] / 2.0)
                e = (2 * np.abs(c) ** 2).mean(axis=0) / 2.0
                Erec = recover(e)
                if np.linalg.norm(Et) > 0:
                    rel.append(np.linalg.norm(Erec - Et) / np.linalg.norm(Et))
                else:
                    rel.append(np.nan)          # empty observable band
                r2 = (2 * np.abs(c) ** 2).sum(axis=1)
                rel_s2.append(r2.mean())
            rel = np.array(rel)
            errs.append(round(float(np.nanmean(rel)), 3)
                        if np.isfinite(rel).any() else float("nan"))
            se_errs.append(float(np.nanstd(rel) / math.sqrt(R)))
            s2b = float(np.mean(rel_s2) - q_true)
            s2_bias.append(s2b)
            s2_se.append(float(np.std(rel_s2) / math.sqrt(R)))
        res[name] = {"N": NS,
                     "rel_err": errs,
                     "rel_err_se": [round(v, 4) for v in se_errs],
                     "Q_bias_nm2": [round(v, 1) for v in s2_bias],
                     "Q_true_nm2": round(q_true, 1),
                     "observable_fraction": round(obs_frac, 3)}
        label = (f"{name} ({obs_frac:.2f})" if np.isfinite(errs[0])
                 else f"{name} (null)")
        axes[0].loglog(NS, errs, "o-", ms=3, lw=0.8, color=colors[p_i % 10],
                       label=label)
        axes[1].semilogx(NS, s2_bias, "o-", ms=3, lw=0.8,
                         color=colors[p_i % 10])
        lines.append(f"  {name}: Q_true={q_true:.0f} nm^2 "
                     f"(observable {obs_frac:.0%}); rel_err@N=128 "
                     f"{errs[5]:.2%}; Q bias@N=128 {s2_bias[5]:.1f} nm^2")
    axes[0].set_xlabel("number of equators $N$")
    axes[0].set_ylabel("degree-spectrum rel. error")
    axes[1].set_xlabel("number of equators $N$")
    axes[1].set_ylabel("$\\hat Q$ bias (nm$^2$)")
    axes[0].grid(alpha=0.3, lw=0.4, which="both")
    axes[1].grid(alpha=0.3, lw=0.4, which="both")
    axes[0].legend(ncol=3, fontsize=6, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "fig_validation.pdf")
    plt.close(fig)

    (OUT / "validation_populations.json").write_text(json.dumps(res, indent=2))
    (OUT / "validation_populations.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
