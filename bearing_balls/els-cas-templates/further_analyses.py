"""Further local analyses from existing data (journal-v1.0).

1. Per-order two-ball comparison (Welch per circular order 9..160).
2. Registration jitter: sd of pairwise best circular shifts per session.
3. Closure drift vs high-order (41..160) content: Spearman correlation.
4. Exact variance of the rotation-average estimator R^2 for a Gaussian
   degree-energy model E_l = C l^-p calibrated to the measured observable
   content; closed form: var(RONq^2) = sum_k 4 sigma_k^4 with
   sigma_k^2 = sum_l E_l ((l-k)!/(l+k)!) P_l^k(0)^2.

Outputs: further_analyses.json / .txt
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import special, stats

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


def load_coeffs(folder: Path, kmax: int = 160) -> np.ndarray:
    """Mean-profile complex coefficients c_k, k = 2..kmax."""
    mp = pd.read_csv(folder / "mean_profile.csv").iloc[:, 1].to_numpy(float)
    c = np.fft.fft(mp) / len(mp)
    return c[2:kmax + 1]


def p_lk_sq(l: int, k: int) -> float:
    return float(special.lpmv(k, l, 0.0)) ** 2


def main() -> None:
    res, lines = {}, ["== FURTHER ANALYSES (journal-v1.0) =="]

    # 1. per-order two-ball comparison
    K = np.arange(9, 161)
    ball1 = np.vstack([load_coeffs(RES / f) for _, b, f in SESSIONS if b == 1])
    ball2 = np.vstack([load_coeffs(RES / f) for _, b, f in SESSIONS if b == 2])
    e1 = 2 * np.abs(ball1) ** 2   # per-order energy of each session
    e2 = 2 * np.abs(ball2) ** 2
    ps = np.array([stats.ttest_ind(e1[:, i], e2[:, i], equal_var=False).pvalue
                   for i in range(len(K))])
    res["per_order_welch"] = {
        "orders": K.tolist(), "p": np.round(ps, 4).tolist(),
        "min_p": round(float(ps.min()), 4),
        "min_p_order": int(K[np.argmin(ps)]),
        "n_below_0.05": int(np.sum(ps < 0.05)),
        "bonferroni_sig": bool(np.any(ps < 0.05 / len(ps)))}
    lines.append("per-order Welch (ball1 vs ball2 energy per order): "
                 f"min p={ps.min():.4f} at k={K[np.argmin(ps)]}, "
                 f"{int(np.sum(ps<0.05))} orders below 0.05, "
                 f"Bonferroni-sig={np.any(ps<0.05/len(ps))}")

    # 2. registration jitter per session
    jitter = {}
    for label, ball, folder_name in SESSIONS:
        folder = RES / folder_name
        table = pd.read_csv(folder / "profile_analysis.csv")
        sweeps = sorted(table["sweep_index"].unique())
        profs = {}
        edges = np.arange(0.0, 360.5, 0.5)
        for s in sweeps:
            g = table[table.sweep_index == s]
            idx = np.digitize(g["angle_deg"], edges) - 1
            vals = g.groupby(idx)["smoothed_profile_nm"].mean()
            prof = np.full(len(edges) - 1, np.nan)
            prof[vals.index] = vals.values
            ok = np.isfinite(prof)
            prof = np.interp(np.arange(len(prof)),
                             np.arange(len(prof))[ok], prof[ok])
            profs[int(s)] = prof - prof.mean()
        shifts = []
        for i, s1 in enumerate(sweeps):
            for s2 in sweeps[i + 1:]:
                a, b = profs[int(s1)], profs[int(s2)]
                A, B = np.fft.rfft(a), np.fft.rfft(b)
                corr = np.fft.irfft(A * np.conj(B), n=len(a))
                corr = np.roll(corr, len(a) // 2)
                shifts.append((int(np.argmax(corr)) - len(a) // 2) * 0.5)
        jitter[label] = {"n_pairs": len(shifts),
                         "sd_deg": round(float(np.std(shifts, ddof=1)), 2),
                         "range_deg": [round(float(min(shifts)), 1),
                                       round(float(max(shifts)), 1)]}
        lines.append(f"  registration jitter {label}: "
                     f"sd={np.std(shifts, ddof=1):.1f} deg "
                     f"({len(shifts)} pairs, range "
                     f"{min(shifts):.0f}..{max(shifts):.0f})")
    res["registration_jitter"] = jitter

    # 3. closure drift vs high-order content
    drift_med, hi_rms, labels = [], [], []
    for label, ball, folder_name in SESSIONS:
        folder = RES / folder_name
        f = folder / "sweep_closure.csv"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        col = [c for c in df.columns if "drift" in c.lower()
               or "delta" in c.lower()][0]
        drift_med.append(float(np.median(np.abs(df[col]))))
        c = load_coeffs(folder)
        hi_rms.append(float(np.sqrt(np.sum(2 * np.abs(c[39:]) ** 2))))
        labels.append(label)
    rho_s, p_s = stats.spearmanr(drift_med, hi_rms)
    res["drift_vs_highorder"] = {
        "sessions": labels, "drift_median_abs": drift_med,
        "high_order_rms": hi_rms, "spearman_r": round(float(rho_s), 3),
        "p": round(float(p_s), 3)}
    lines.append("closure drift vs high-order RMS: "
                 f"Spearman r={rho_s:.2f}, p={p_s:.3f}")

    # 4. exact variance of the rotation-average estimator
    K_filter = 9
    w = {}                      # w_l for K=8 filter
    for l in range(9, 41):
        w[l] = 2 * sum(math.factorial(l - k) / math.factorial(l + k)
                       * p_lk_sq(l, k) for k in range(K_filter, l + 1))
    target = 1784.0             # ball-1 observable content (nm^2)
    est = {}
    for p in (2.0, 2.5, 3.0):
        norm = sum(w[l] * l ** (-p) for l in range(9, 41))
        C = target / norm
        E_l = {l: C * l ** (-p) for l in range(9, 41)}
        mean = sum(w[l] * E_l[l] for l in E_l)
        var = 0.0
        for k in range(K_filter, 41):
            sig2 = sum(E_l[l] * math.factorial(l - k) / math.factorial(l + k)
                       * p_lk_sq(l, k) for l in range(max(k, 9), 41))
            var += 4 * sig2 ** 2
        se4 = math.sqrt(var / 4)
        n10 = var / (0.1 * mean) ** 2
        n05 = var / (0.05 * mean) ** 2
        est[str(p)] = {"C": round(C, 2), "mean_nm2": round(mean, 1),
                       "var_nm4": round(var, 1),
                       "SE_n4_nm2": round(se4, 1),
                       "N_10pct": round(n10, 1), "N_5pct": round(n05, 1)}
        lines.append(f"  E_l ~ l^-{p}: mean={mean:.0f} nm^2 "
                     f"var={var:.0f} nm^4 SE(n=4)={se4:.0f} nm^2 "
                     f"N(10%)={n10:.0f} N(5%)={n05:.0f}")
    res["estimator_variance"] = est

    (OUT / "further_analyses.json").write_text(json.dumps(res, indent=2))
    (OUT / "further_analyses.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
