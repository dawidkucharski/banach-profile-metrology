"""Positive demonstration: 2D equatorial profiles -> 3D form content.

1. Closed-form (exact) and Monte Carlo verification that the rotation-
   average estimator <RONq^2> over random equators recovers
   sum_l w_l E_l with zero bias; SE vs N converges like the closed-form
   variance bound.
2. Conditional sphericity estimates: inverting the measured observable
   content S2_hat under a power-law degree-spectrum prior
   E_l = C l^-p gives the implied total RMS form content over degrees
   9..40 for each ball.

Outputs: estimator_demo.json / .txt and fig_estimator_mc.pdf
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
RNG = np.random.default_rng(20261212)
L_MAX = 40
K_MIN = 9


def w_l(l: int) -> float:
    return 2 * sum(math.factorial(l - k) / math.factorial(l + k)
                   * float(special.lpmv(k, l, 0.0)) ** 2
                   for k in range(K_MIN, l + 1))


def sigma_k2(E_l: dict) -> np.ndarray:
    """Variance of c_k for k = K_MIN..L_MAX under degree energies E_l."""
    out = []
    for k in range(K_MIN, L_MAX + 1):
        s = 0.0
        for l in range(max(k, K_MIN), L_MAX + 1):
            s += E_l[l] * math.factorial(l - k) / math.factorial(l + k) \
                * float(special.lpmv(k, l, 0.0)) ** 2
        out.append(s)
    return np.array(out)


def main() -> None:
    res, lines = {}, ["== 2D -> 3D DEMONSTRATION =="]

    # calibrate per ball
    observed = {"ball 1": 1784.0, "ball 2": 739.0}
    p_models = [2.0, 2.5, 3.0]
    for name, s2 in observed.items():
        for p in p_models:
            w = {l: w_l(l) for l in range(K_MIN, L_MAX + 1)}
            C = s2 / sum(w[l] * l ** (-p) for l in w)
            total = C * sum(l ** (-p) for l in w)          # implied sum E_l
            ratio = total / s2
            lines.append(f"  {name}, E_l~l^-{p}: C={C:.1f} "
                         f"S2_obs={s2:.0f} -> S2_tot={total:.0f} nm^2 "
                         f"(RMS {math.sqrt(total):.1f} nm), "
                         f"factor {ratio:.2f}x observable")
            res.setdefault(name, {})[f"p{p}"] = {
                "C": round(C, 1), "S2_total_nm2": round(total, 1),
                "RMS_nm": round(math.sqrt(total), 1),
                "factor": round(ratio, 2)}

    # exact + MC recovery for the ball-1 calibration
    p = 2.5
    w = {l: w_l(l) for l in range(K_MIN, L_MAX + 1)}
    C = observed["ball 1"] / sum(w[l] * l ** (-p) for l in w)
    E_l = {l: C * l ** (-p) for l in w}
    sig2 = sigma_k2(E_l)
    mean_exact = 2.0 * float(sig2.sum())                  # = sum w_l E_l
    var_exact = 4.0 * float((sig2 ** 2).sum())            # 4 sigma_k^4

    n_trials = 2_000_000
    c = (RNG.standard_normal((n_trials, len(sig2)))
         + 1j * RNG.standard_normal((n_trials, len(sig2))))
    c *= np.sqrt(sig2[None, :] / 2.0)                     # E|c|^2 = sig2
    r2 = 2.0 * np.abs(c) ** 2                             # per-equator R^2
    r2 = r2.sum(axis=1)
    bias = float(r2.mean()) - mean_exact
    mc_var = float(r2.var(ddof=1))
    res["mc"] = {"n_trials": n_trials, "mean_exact_nm2": round(mean_exact, 2),
                 "mc_mean_nm2": round(float(r2.mean()), 2),
                 "bias_nm2": round(bias, 3),
                 "var_exact_nm4": round(var_exact, 1),
                 "var_mc_nm4": round(mc_var, 1)}
    lines.append(f"  MC recovery: E[R^2] exact={mean_exact:.2f} "
                 f"MC={r2.mean():.2f} (bias {bias:.3f} nm^2); "
                 f"var exact={var_exact:.0f} MC={mc_var:.0f} nm^4")

    # SE vs N: MC and closed form
    Ns = [4, 8, 16, 32, 64, 128]
    se_mc, se_ex = [], []
    for N in Ns:
        idx = RNG.integers(0, n_trials, size=(4000, N))
        se_mc.append(float(r2[idx].mean(axis=1).std(ddof=1)))
        se_ex.append(math.sqrt(var_exact / N))
    res["se_vs_N"] = {"N": Ns, "SE_mc": [round(v, 1) for v in se_mc],
                      "SE_closed": [round(v, 1) for v in se_ex]}
    lines.append("  SE vs N: " + " ".join(
        f"N={N}: MC={m:.0f}/closed={e:.0f}"
        for N, m, e in zip(Ns, se_mc, se_ex)))

    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    ax.loglog(Ns, se_ex, "o-", ms=4, color="#0072B2",
              label="closed form $\\sqrt{\\mathrm{var}/N}$")
    ax.loglog(Ns, se_mc, "s--", ms=4, color="#d95319",
              label="Monte Carlo ($2\\times10^6$ equators)")
    ax.set_xlabel("number of random equators $N$")
    ax.set_ylabel("SE of $\\hat{S}^2$ (nm$^2$)")
    ax.grid(alpha=0.3, lw=0.4, which="both")
    ax.legend(frameon=True, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_estimator_mc.pdf")
    plt.close(fig)

    (OUT / "estimator_demo.json").write_text(json.dumps(res, indent=2))
    (OUT / "estimator_demo.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
