"""Between-session repeatability and ball-vs-session variance components.

Reads balls_summary.csv (one row per ball x session x variant), picks a common
recipe, and decomposes the total variance of each descriptor into:

  sigma_session^2  = within-ball scatter across re-mounted sessions (MSW)
  sigma_ball^2     = between-ball scatter beyond sessions
                      (MSB - MSW) / n0   [unbalanced nested design]
  discrimination limit = t_95(N-g) * sqrt(2 * MSW)
                      (smallest ball-to-ball difference detectable at the
                       session-limited resolution)

Outputs: session_variance.json and session_variance.pdf (one panel per
descriptor: value vs session, coloured by ball).

Usage:
  .venv/bin/python scripts/session_variance_analysis.py
      [--summary results/bearing_ball_profile_analysis/balls_summary.csv]
      [--recipe no_sweep01_h8_close]
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import f as f_dist, t as t_dist

RECIPES = ["h8_close", "no_sweep0_h8_close", "no_sweep01_h8_close",
           "no_sweep016_h8_close", "no_sweep0136_h8_close"]
DESCRIPTOR_KEYS = [
    "roundness_RONt_nm", "roundness_RONq_nm", "profile_smoothed_Ra_nm",
    "profile_smoothed_Rz_nm", "banach_linf_nm", "banach_l2_rms_nm",
    "mean_profile_roundness_RONt_nm", "mean_profile_roundness_RONq_nm",
    "mean_profile_Ra_nm", "mean_profile_banach_linf_nm",
]


def parse_session(variant: str) -> str:
    """Extract the session tag from a variant name ('' -> s1)."""
    for recipe in RECIPES:
        if variant.endswith(recipe):
            middle = variant[: -len(recipe)].rstrip("_")
            for ball in range(1, 100):
                prefix = f"bearing_ball_{ball}_waxed7"
                if middle.startswith(prefix):
                    tag = middle[len(prefix):].strip("_")
                    return tag if tag else "s1"
    return "s1"


def variance_components(groups: dict[int, list[float]]) -> dict:
    """Unbalanced one-way ANOVA variance components for ball groups."""
    group_ids = list(groups)
    means = {g: float(np.mean(v)) for g, v in groups.items()}
    counts = {g: len(v) for g, v in groups.items()}
    total_n = sum(counts.values())
    grand = float(np.sum([np.sum(v) for v in groups.values()]) / total_n)
    ssb = float(np.sum([counts[g] * (means[g] - grand) ** 2 for g in group_ids]))
    ssw = float(np.sum([np.sum((np.asarray(v) - means[g]) ** 2) for g, v in groups.items()]))
    dfb = len(group_ids) - 1
    dfw = total_n - len(group_ids)
    msb = ssb / dfb if dfb else np.nan
    msw = ssw / dfw if dfw else np.nan
    n0 = (total_n - np.sum([counts[g] ** 2 for g in group_ids]) / total_n) / max(1, dfb)
    var_session = float(msw) if np.isfinite(msw) else np.nan
    var_ball = float((msb - msw) / n0) if (np.isfinite(msb) and np.isfinite(msw)) else np.nan
    f_stat = float(msb / msw) if (np.isfinite(msb) and np.isfinite(msw) and msw > 0) else np.nan
    p_value = float(f_dist.sf(f_stat, dfb, dfw)) if np.isfinite(f_stat) else np.nan
    t_crit = float(t_dist.ppf(0.975, dfw)) if dfw > 0 else np.nan
    return {
        "grand_mean_nm": grand,
        "per_ball_mean_nm": means,
        "sessions_per_ball": counts,
        "sigma_session_nm": float(np.sqrt(max(var_session, 0.0))),
        "sigma_ball_nm": float(np.sqrt(max(var_ball, 0.0))) if np.isfinite(var_ball) else np.nan,
        "f_stat": f_stat, "p_value": p_value, "df_ball": dfb, "df_session": dfw,
        "discrimination_limit_nm": float(t_crit * np.sqrt(2.0 * max(var_session, 0.0))) if np.isfinite(t_crit) else np.nan,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", default="results/bearing_ball_profile_analysis/balls_summary.csv")
    parser.add_argument("--recipe", default="auto_h8_close",
                        help="Recipe suffix (auto_h8_close preferred; falls back to no_sweep01_h8_close)")
    args = parser.parse_args()

    summary_path = Path(args.summary)
    summary = pd.read_csv(summary_path)
    if "session" not in summary.columns:
        summary["session"] = summary["variant"].map(parse_session)

    selected = summary[summary["variant"].str.endswith(args.recipe)].copy()
    if selected.empty and args.recipe != "no_sweep01_h8_close":
        args.recipe = "no_sweep01_h8_close"
        selected = summary[summary["variant"].str.endswith(args.recipe)].copy()
    selected = selected.sort_values(["ball", "session"])
    print(f"recipe {args.recipe}: {len(selected)} sessions across balls "
          f"{sorted(selected['ball'].unique())}")

    results: dict[str, dict] = {}
    fig, axes = plt.subplots(2, 5, figsize=(16, 7))
    axes = axes.ravel()
    for ax, key in zip(axes, DESCRIPTOR_KEYS):
        groups: dict[int, list[float]] = {}
        for ball, group in selected.groupby("ball"):
            groups[int(ball)] = [float(v) for v in group[key]]
        results[key] = variance_components(groups)
        markers = ["o", "s", "^", "D", "v"]
        for index, (ball, values) in enumerate(groups.items()):
            ax.plot(range(1, len(values) + 1), values, marker=markers[index % 5],
                    linestyle="none", label=f"ball {ball}", color=f"C{index}")
            ax.axhline(np.mean(values), color=f"C{index}", linestyle="--", linewidth=0.8)
        ax.set_title(f"{key}\n\u03c3_session {results[key]['sigma_session_nm']:.0f} nm, "
                     f"discr. limit {results[key]['discrimination_limit_nm']:.0f} nm", fontsize=8)
        ax.set_xlabel("session")
        ax.set_ylabel("nm")
        ax.legend(fontsize=7)
    fig.suptitle(f"Between-session repeatability (recipe {args.recipe})")
    fig.tight_layout()
    out_dir = summary_path.parent
    fig.savefig(out_dir / "session_variance.pdf", format="pdf")
    plt.close(fig)
    (out_dir / "session_variance.json").write_text(json.dumps(results, indent=2))

    print(f"\n{'descriptor':38s} {'s_sess':>7s} {'s_ball':>7s} {'discr.lim':>9s} {'F':>6s} {'p':>7s}")
    for key in DESCRIPTOR_KEYS:
        r = results[key]
        print(f"{key:38s} {r['sigma_session_nm']:7.0f} {r['sigma_ball_nm']:7.0f} "
              f"{r['discrimination_limit_nm']:9.0f} {r['f_stat']:6.2f} {r['p_value']:7.3f}")
    print(f"\nwritten to {out_dir / 'session_variance.json'} and {out_dir / 'session_variance.pdf'}")


if __name__ == "__main__":
    main()
