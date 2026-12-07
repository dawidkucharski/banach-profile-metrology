"""Power analysis: how many sessions and balls do we need?

Two questions answered from the measured between-session scatter:

A) Two-ball discrimination (current phase): with k sessions per ball and the
   measured sigma_session, what ball-to-ball difference Delta is detectable at
   80 % power (two-sided t-test, alpha = 0.05)? Power is exact (noncentral t):
       df = 2k - 2, noncentrality = Delta / sqrt(2 sigma_session^2 / k).

B) Lot statistics (10-ball phase): given sigma_session, how many balls n are
   needed so the 95 % confidence interval of the between-ball standard
   deviation is within +/-X % (chi-square interval for a variance with n-1 df)?

Outputs: power_analysis.json + power_analysis.pdf (power curves per descriptor).

Usage:
  .venv/bin/python scripts/power_analysis.py [--summary ...] [--recipe ...]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2, nct, t as t_dist

from session_variance_analysis import DESCRIPTOR_KEYS, parse_session, variance_components

ALPHA = 0.05
TARGET_POWER = 0.8
DELTA_GRID_NM = [50, 100, 200, 400, 800]
K_GRID = list(range(1, 11))


def two_ball_power(delta_nm: float, sigma_session_nm: float, k: int) -> float:
    """Exact power of a two-sided two-sample t-test with k sessions per ball."""
    df = 2 * k - 2
    if df < 1 or sigma_session_nm <= 0:
        return 0.0
    noncentrality = delta_nm / np.sqrt(2.0 * sigma_session_nm**2 / k)
    critical = float(t_dist.ppf(1.0 - ALPHA / 2.0, df))
    return float(nct.sf(critical, df, noncentrality) + nct.cdf(-critical, df, noncentrality))


def minimal_detectable(sigma_session_nm: float, k: int, target_power: float = TARGET_POWER) -> float:
    """Smallest Delta with power >= target (bracketed search)."""
    if sigma_session_nm <= 0:
        return np.nan
    lo, hi = 0.0, max(1.0, 20.0 * sigma_session_nm)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if two_ball_power(mid, sigma_session_nm, k) < target_power:
            lo = mid
        else:
            hi = mid
    return hi


def lot_precision(n: int, confidence: float = 0.95) -> tuple[float, float]:
    """(lower, upper) relative half-widths of the CI for a std dev with n balls."""
    df = n - 1
    if df < 1:
        return np.nan, np.nan
    lo = np.sqrt(df / chi2.ppf(1 - (1 - confidence) / 2, df))
    hi = np.sqrt(df / chi2.ppf((1 - confidence) / 2, df))
    return (1.0 - lo) / lo, (hi - 1.0)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", default="results/bearing_ball_profile_analysis/balls_summary.csv")
    parser.add_argument("--recipe", default="auto_h8_close",
                        help="Recipe suffix (auto_h8_close preferred; falls back to no_sweep01_h8_close)")
    args = parser.parse_args()

    summary = pd_read(args.summary)
    if "session" not in summary.columns:
        summary["session"] = summary["variant"].map(parse_session)
    selected = summary[summary["variant"].str.endswith(args.recipe)]
    if selected.empty and args.recipe != "no_sweep01_h8_close":
        args.recipe = "no_sweep01_h8_close"
        selected = summary[summary["variant"].str.endswith(args.recipe)]
    sigmas: dict[str, float] = {}
    for key in DESCRIPTOR_KEYS:
        groups = {int(b): [float(v) for v in g[key]] for b, g in selected.groupby("ball")}
        components = variance_components(groups)
        sigmas[key] = components["sigma_session_nm"]

    results = {}
    print(f"\nminimal detectable ball difference (power {TARGET_POWER:.0%}, alpha {ALPHA}) at k sessions/ball:")
    print(f"{'descriptor':38s} {'k=3':>9s} {'k=5':>9s} {'k=8':>9s}")
    for key in DESCRIPTOR_KEYS:
        sigma = sigmas[key]
        if not np.isfinite(sigma) or sigma <= 0:
            continue
        row = {}
        for k in (3, 5, 8):
            row[f"k{k}"] = minimal_detectable(sigma, k)
        results[key] = {"sigma_session_nm": sigma, **row}
        print(f"{key:38s} {row['k3']:9.0f} {row['k5']:9.0f} {row['k8']:9.0f} nm")

    print("\nlot phase: balls n needed so the 95% CI of the between-ball sd is within +/-X %:")
    print(f"{'precision':>10s} {'n_balls':>8s}")
    for target in (0.5, 0.3, 0.2):
        n = 2
        while n < 300:
            lo, hi = lot_precision(n)
            if max(lo, hi) <= target:
                break
            n += 1
        results.setdefault("lot_sizing", {})[f"plus_minus_{int(target*100)}pct"] = n
        print(f"{f'+/-{int(target*100)}%':>10s} {n:8d}")

    fig, axes = plt.subplots(2, 5, figsize=(16, 7))
    axes = axes.ravel()
    for ax, key in zip(axes, DESCRIPTOR_KEYS):
        sigma = sigmas.get(key, np.nan)
        if not np.isfinite(sigma) or sigma <= 0:
            ax.set_title(f"{key}\n(no sigma_session yet)")
            continue
        for delta in DELTA_GRID_NM:
            powers = [two_ball_power(delta, sigma, k) for k in K_GRID]
            ax.plot(K_GRID, powers, marker="o", label=f"{delta} nm")
        ax.axhline(TARGET_POWER, color="k", linestyle=":", linewidth=0.8)
        ax.set_title(f"{key}\nsigma_session {sigma:.0f} nm", fontsize=8)
        ax.set_xlabel("sessions per ball")
        ax.set_ylabel("power")
        ax.set_ylim(0, 1.02)
        ax.legend(fontsize=6)
    fig.suptitle("Power to detect a ball-to-ball difference (two balls, k sessions each)")
    fig.tight_layout()
    out_dir = Path(args.summary).parent
    fig.savefig(out_dir / "power_analysis.pdf", format="pdf")
    plt.close(fig)
    (out_dir / "power_analysis.json").write_text(json.dumps(results, indent=2))
    print(f"\nwritten to {out_dir / 'power_analysis.json'} and {out_dir / 'power_analysis.pdf'}")
    print("NOTE: sigma_session is estimated from the sessions collected so far — it sharpens as B2, A3, ... arrive.")


def pd_read(path: str):
    import pandas as pd
    return pd.read_csv(path)


if __name__ == "__main__":
    main()
