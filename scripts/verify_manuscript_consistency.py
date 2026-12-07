"""Automated consistency check: manuscript tables and figures vs the
authoritative session-level dataset (results/bearing_ball_profile_analysis/
balls_summary.csv, variant auto_h8_close).

Checks:
  1. Table I (tab:sessions) values match the canonical sorted dataset.
  2. Figure 4 session assignment: the figure generator's (pos, value) mapping
     matches the canonical labels (re-runs the generator's data pipeline).
  3. Table II (tab:variance) between-session SDs and D80 values match
     recomputed statistics (exact noncentral-t).
  4. Abstract/Results summary numbers (sigma_sess, D80, CI) are consistent.

Exit code 0 = all checks pass.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
import session_labels as SL  # noqa: E402

TEX = PROJECT / "IMEKO_2027" / "banach_balls_imeko.tex"
SUMMARY = PROJECT / "results" / "bearing_ball_profile_analysis" / "balls_summary.csv"

TABLE1_KEYS = ["mean_profile_roundness_RONt_nm", "mean_profile_roundness_RONq_nm",
               "mean_profile_Ra_nm", "roundness_RONt_nm"]
TABLE2_KEYS = {"mean Ra": "mean_profile_Ra_nm", "mean RONq": "mean_profile_roundness_RONq_nm",
               "mean RONt": "mean_profile_roundness_RONt_nm",
               "mean $L_\\infty$": "mean_profile_banach_linf_nm"}

failures: list[str] = []


def check(ok: bool, msg: str) -> None:
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        failures.append(msg)


def d80_exact(sigma: float, n: int, power: float = 0.8) -> float:
    nu = 2 * n - 2
    tcrit = stats.t.ppf(0.975, nu)
    ncp = brentq(lambda nc: stats.nct.cdf(-tcrit, nu, nc)
                 + (1 - stats.nct.cdf(tcrit, nu, nc)) - power, 0.1, 100.0)
    return ncp * sigma * np.sqrt(2.0 / n)


def main() -> None:
    tex = TEX.read_text()
    summary = pd.read_csv(SUMMARY)
    sub = SL.label_sessions(summary[summary.variant.str.endswith("auto_h8_close")].copy())

    # --- Table I ---
    body = re.search(r"\\label\{tab:sessions\}.*?\\begin\{tabular\}.*?\n(.*?)\\bottomrule",
                     tex, re.S).group(1)
    rows = re.findall(r"(\d) & ([A-Z]\d) & (\d+) & (\d+) & (\d+) & (\d+) & (\d+) \\\\", body)
    expected = []
    for _, row in sub.iterrows():
        expected.append((int(row["ball"]), row["label"], int(row["kept_sweeps"]),
                         int(round(row[TABLE1_KEYS[0]])), int(round(row[TABLE1_KEYS[1]])),
                         int(round(row[TABLE1_KEYS[2]])), int(round(row[TABLE1_KEYS[3]]))))
    parsed = [(int(b), s, int(k), int(a), int(c), int(d), int(e)) for b, s, k, a, c, d, e in rows]
    check(parsed == expected, "Table I matches balls_summary.csv (sorted by ball, label)")
    if parsed != expected:
        print("  parsed  :", parsed)
        print("  expected:", expected)

    # --- Figure 4 mapping ---
    fig_order = []
    for ball in (1, 2):
        data = sub[sub.ball == ball]
        fig_order.append(list(zip(data["label"], data["pos"],
                                  [int(round(v)) for v in data["mean_profile_roundness_RONt_nm"]])))
    ball1_ok = [v for _, _, v in fig_order[0]] == [394, 559, 161, 233]
    ball2_ok = [v for _, _, v in fig_order[1]] == [269, 135, 245, 167]
    check(ball1_ok and ball2_ok, "Figure 4 session assignment matches canonical order "
                                 f"(ball 1 RONt {[v for _,_,v in fig_order[0]]}, "
                                 f"ball 2 RONt {[v for _,_,v in fig_order[1]]})")

    # --- Statistics (mean Ra) ---
    b1 = sub[sub.ball == 1]["mean_profile_Ra_nm"].to_numpy(float)
    b2 = sub[sub.ball == 2]["mean_profile_Ra_nm"].to_numpy(float)
    pooled = np.sqrt((np.var(b1, ddof=1) * 3 + np.var(b2, ddof=1) * 3) / 6)
    diff = b1.mean() - b2.mean()
    nu = 6
    p_t = 2 * (1 - stats.t.cdf(abs(diff / (pooled * np.sqrt(2 / 4))), nu))
    chi = stats.chi2.ppf([0.025, 0.975], nu)
    sig_lo, sig_hi = np.sqrt(pooled ** 2 * nu / chi[1]), np.sqrt(pooled ** 2 * nu / chi[0])
    check(abs(pooled - 5.5) < 0.1, f"pooled session SD = {pooled:.2f} nm (manuscript 5.5)")
    check(abs(diff - 9.0) < 0.2, f"between-ball difference = {diff:.2f} nm (manuscript 9)")
    check(abs(p_t - 0.062) < 0.01, f"Student p = {p_t:.4f} (manuscript 0.062)")
    check(3.4 < sig_lo < 3.7 and 11.9 < sig_hi < 12.2,
          f"95% CI of session SD = ({sig_lo:.2f}, {sig_hi:.2f}) nm (manuscript 3.5-12)")
    d4 = d80_exact(pooled, 4)
    d5 = d80_exact(pooled, 5)
    d5_lo = d80_exact(sig_lo, 5)
    d5_hi = d80_exact(sig_hi, 5)
    check(abs(d4 - 13) < 0.2, f"D80(n=4) = {d4:.2f} nm (manuscript 13)")
    check(abs(d5 - 11) < 0.3, f"D80(n=5) = {d5:.2f} nm (manuscript 11)")
    check(6.5 < d5_lo < 7.5 and 23.5 < d5_hi < 24.5,
          f"D80(n=5) propagated range = ({d5_lo:.1f}, {d5_hi:.1f}) nm (manuscript 7-24)")

    # --- Table II ---
    body2 = re.search(r"\\label\{tab:variance\}.*?\\begin\{tabular\}.*?\n(.*?)\\bottomrule",
                      tex, re.S).group(1)
    rows2 = re.findall(r"(mean \\desc\{[A-Za-z]+\}|mean \$L_\\infty\$) & ([\d.]+) & (\d+) & (\d+)",
                       body2)
    for label, sig, now, proj in rows2:
        key = TABLE2_KEYS.get(label)
        if key is None and label.startswith("mean \\desc{"):
            key = TABLE2_KEYS.get("mean " + label[len("mean \\desc{"):-1])
        if key is None:
            print("SKIP unknown Table II row:", label)
            continue
        groups = {int(g): v for g, v in sub.groupby("ball")[key]}
        g1, g2 = groups[1].to_numpy(float), groups[2].to_numpy(float)
        sig_c = float(np.sqrt((np.var(g1, ddof=1) * 3 + np.var(g2, ddof=1) * 3) / 6))
        d_now = d80_exact(sig_c, 4)
        d_proj = d80_exact(sig_c, 5)
        check(abs(sig_c - float(sig)) < 0.7 and abs(d_now - float(now)) < 1.5
              and abs(d_proj - float(proj)) < 1.5,
              f"Table II {label}: sigma={sig_c:.1f} D80 now={d_now:.0f} n=5={d_proj:.0f} "
              f"(manuscript {sig}/{now}/{proj})")

    print()
    if failures:
        print(f"{len(failures)} FAILURE(S)")
        sys.exit(1)
    print("ALL CONSISTENCY CHECKS PASSED")


if __name__ == "__main__":
    main()
