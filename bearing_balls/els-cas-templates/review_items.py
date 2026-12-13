"""Review-response analyses: observability bound, per-ball planning,
observability-matrix conditioning, coherent vs incoherent spectra.

All quantities traceable to spectral_orders.json and the verified
kernel K[k,l] = (l-k)!/(l+k)! P_l^k(0)^2.

Outputs: review_observability.json / .txt, fig_coh_inc.pdf,
fig_matrix_conditioning.pdf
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
K_MIN, L_MIN = 9, 9
RNG = np.random.default_rng(20261213)


def kernel(kmin: int, lmax: int) -> tuple[np.ndarray, np.ndarray]:
    ls = np.arange(L_MIN, lmax + 1)
    ks = np.arange(kmin, lmax + 1)
    K = np.zeros((len(ks), len(ls)))
    for i, k in enumerate(ks):
        for j, l in enumerate(ls):
            if l >= k:
                K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                           * float(special.lpmv(k, l, 0.0)) ** 2)
    return K, ks


def w_ls(lmax: int) -> tuple[np.ndarray, np.ndarray]:
    K, _ = kernel(K_MIN, lmax)
    ls = np.arange(L_MIN, lmax + 1)
    return 2 * K.sum(axis=0), ls


def main() -> None:
    res, lines = {}, ["== REVIEW RESPONSE: OBSERVABILITY =="]

    # 1. observable-band RMS bound (no spectral prior)
    w, ls = w_ls(40)
    wmin = float(w.min())
    wmax_conservative = 1.0
    res["weights"] = {"w_min": round(wmin, 4),
                      "w_min_at_l": int(ls[int(np.argmin(w))]),
                      "w_max_at_40": round(float(w[-1]), 4)}
    lines.append(f"  w_l (l=9..40): min={wmin:.4f} at l="
                 f"{ls[int(np.argmin(w))]}, w_40={w[-1]:.4f}")
    for name, q in [("ball 1", 1784.0), ("ball 2", 739.0)]:
        lo = math.sqrt(q / wmax_conservative)
        hi = math.sqrt(q / wmin)
        res.setdefault("bound", {})[name] = {"Q_nm2": q,
                                             "S_obs_lo_nm": round(lo, 1),
                                             "S_obs_hi_nm": round(hi, 1)}
        lines.append(f"  {name}: Q={q:.0f} nm^2 -> "
                     f"{lo:.1f} <= S_obs <= {hi:.1f} nm "
                     f"(w_min={wmin:.4f}, conservative w_max=1)")

    # 2. per-ball planning with CV uncertainty
    spec = json.loads((OUT / "spectral_orders.json").read_text())
    for ball, labs in [(1, ["A2", "A3", "A4", "A5"]),
                       (2, ["B1", "B2", "B3", "B4"])]:
        v = np.array([spec[l]["ronq_mean_nm"] ** 2 for l in labs])
        cv = v.std(ddof=1) / v.mean()
        n10 = (cv / 0.10) ** 2
        n05 = (cv / 0.05) ** 2
        boot = np.array([np.std(RNG.choice(v, size=4, replace=True), ddof=1)
                         / np.mean(RNG.choice(v, size=4, replace=True))
                         for _ in range(200000)])
        cv_ci = (float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5)))
        res.setdefault("planning", {})[f"ball {ball}"] = {
            "CV": round(float(cv), 3),
            "CV_boot95": [round(c, 3) for c in cv_ci],
            "N_10pct": round(float(n10), 0),
            "N_5pct": round(float(n05), 0)}
        lines.append(f"  ball {ball}: CV(R^2)={cv:.2f} "
                     f"(boot 95% CI {cv_ci[0]:.2f}-{cv_ci[1]:.2f}), "
                     f"N(10%)={n10:.0f}, N(5%)={n05:.0f}")

    # 3. observability matrix conditioning vs degree truncation
    cond = {}
    for lmax in (20, 30, 40, 60, 80):
        K, ks = kernel(K_MIN, lmax)
        s = np.linalg.svd(K, compute_uv=False)
        cond[lmax] = {"rank": int(np.sum(s > 1e-12 * s[0])),
                      "cond_num": round(float(s[0] / s[-1]), 1),
                      "s_min": round(float(s[-1]), 6),
                      "s_max": round(float(s[0]), 4)}
        lines.append(f"  L={lmax}: rank={cond[lmax]['rank']}, "
                     f"cond={cond[lmax]['cond_num']:.1e}")
    res["conditioning"] = cond

    # 4. coherent vs incoherent per-order spectra (info-loss diagnostic)
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.0))
    labels = [("A2", 1), ("A3", 1), ("A4", 1), ("A5", 1),
              ("B1", 2), ("B2", 2), ("B3", 2), ("B4", 2)]
    band = slice(7, 39)          # orders 9..40
    coh_tot, inc_tot, names = [], [], []
    for lab, ball in labels:
        d = spec[lab]
        pcoh = np.array(d["coherent_amp_nm"]) ** 2 / 2     # 2|c_bar|^2
        pinc = np.array(d["mean_amp_nm"]) ** 2 / 2         # <2|c_k|^2>
        ratio = np.where(pinc > 0, pcoh / pinc, np.nan)
        axes[0].plot(range(2, 161), np.where(np.isfinite(ratio), ratio, 0),
                     lw=0.7, alpha=0.8, label=lab)
        coh_tot.append(pcoh[band].sum())
        inc_tot.append(pinc[band].sum())
        names.append(lab)
    axes[0].set_xlabel("circular order $k$")
    axes[0].set_ylabel("$P_k^{\\mathrm{coh}}/P_k^{\\mathrm{inc}}$")
    axes[0].set_ylim(0, 1.05)
    axes[0].grid(alpha=0.3, lw=0.4)
    axes[0].legend(ncol=2, fontsize=6, loc="upper right")
    coh_tot = np.array(coh_tot)
    inc_tot = np.array(inc_tot)
    axes[1].scatter(inc_tot, coh_tot, s=18)
    lim = [0, max(inc_tot.max(), coh_tot.max()) * 1.05]
    axes[1].plot(lim, lim, "k--", lw=0.8)
    for x, y, t in zip(inc_tot, coh_tot, names):
        axes[1].annotate(t, (x, y), fontsize=6, xytext=(3, 3),
                         textcoords="offset points")
    axes[1].set_xlabel("incoherent band energy (nm$^2$)")
    axes[1].set_ylabel("coherent band energy (nm$^2$)")
    axes[1].grid(alpha=0.3, lw=0.4)
    fig.tight_layout()
    fig.savefig(OUT / "fig_coh_inc.pdf")
    plt.close(fig)

    # conditioning figure
    fig2, ax2 = plt.subplots(figsize=(4.6, 3.0))
    lmaxs = sorted(cond)
    ax2.semilogy(lmaxs, [cond[l]["cond_num"] for l in lmaxs], "o-", ms=4)
    ax2.set_xlabel("maximum degree $L$")
    ax2.set_ylabel("condition number of $B$")
    ax2.grid(alpha=0.3, lw=0.4, which="both")
    fig2.tight_layout()
    fig2.savefig(OUT / "fig_matrix_conditioning.pdf")
    plt.close(fig2)

    (OUT / "review_observability.json").write_text(json.dumps(res, indent=2))
    (OUT / "review_observability.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
