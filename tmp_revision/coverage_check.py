"""Coverage check of the k=2 interval on the COMBINED (Type A + Type B)
propagated distribution for all eight sessions, plus closure-drift scatter
verification.

Combined distribution: MC Type-B samples (10,000 per descriptor) convolved
with the Type-A Gaussian (u_A from metrics.json, Student-t/jackknife derived).
Coverage = fraction of combined samples within estimate +/- 2*u_c.

Also verifies the A2 half-range Type A and the 100 nm closure-drift input
against the sweep_closure.csv files.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = PROJECT / "tmp_revision"

LABELS = ["A2", "A3", "A4", "A5", "B1", "B2", "B3", "B4"]
DIRS = {
    "A2": "bearing_ball_1_waxed7_repeat_auto_h8_close",
    "A3": "bearing_ball_1_waxed7_s3_auto_h8_close",
    "A4": "bearing_ball_1_waxed7_s4_auto_h8_close",
    "A5": "bearing_ball_1_waxed7_s5_auto_h8_close",
    "B1": "bearing_ball_2_waxed7_auto_h8_close",
    "B2": "bearing_ball_2_waxed7_s2_auto_h8_close",
    "B3": "bearing_ball_2_waxed7_s3_auto_h8_close",
    "B4": "bearing_ball_2_waxed7_s4_auto_h8_close",
}
KEYS = {
    "RONt": "mean_profile_roundness_RONt_nm",
    "RONq": "mean_profile_roundness_RONq_nm",
    "Ra": "mean_profile_Ra_nm",
    "Linf": "mean_profile_banach_linf_nm",
}


def main() -> None:
    rng = np.random.default_rng(20261207)
    lines: list[str] = []
    coverage = {}
    for label in LABELS:
        folder = RES / DIRS[label]
        metrics = json.load(open(folder / "metrics.json"))
        budget = json.load(open(folder / "uncertainty_budget.json"))
        samples = json.load(open(OUT / f"mc_samples_{label}.json"))
        lines.append(f"== {label} ==")
        coverage[label] = {}
        for short, key in KEYS.items():
            b = budget[key]
            u_a, u_b, u_c = b["u_A_nm"], b["u_B_mc_nm"], b["u_c_nm"]
            est = float(metrics[key])
            mc = np.array([v for v in samples[key] if np.isfinite(v)], dtype=np.float64)
            if mc.size == 0:
                lines.append(f"  {short:5s}: NO SAMPLES")
                continue
            # combined distribution = Type B MC + Type A Gaussian
            combined = mc + rng.normal(0.0, u_a, size=mc.size)
            cov_combined = float(np.mean(np.abs(combined - est) <= 2.0 * u_c))
            cov_b_only = float(np.mean(np.abs(mc - est) <= 2.0 * u_c))
            coverage[label][short] = cov_combined
            lines.append(f"  {short:5s}: u_A={u_a:6.1f} u_B={u_b:6.1f} u_c={u_c:6.1f} "
                         f"cov_combined={cov_combined:.3f} cov_TypeB_only={cov_b_only:.3f}")
        lines.append("")

    # coverage summary across sessions
    for short in KEYS:
        vals = [coverage[l][short] for l in LABELS if short in coverage[l]]
        lines.append(f"{short}: combined coverage range over 8 sessions: "
                     f"{min(vals):.3f}-{max(vals):.3f}, mean {np.mean(vals):.3f}")

    # closure-drift scatter across all sweeps/sessions
    lines.append("\n== closure-drift scatter (sweep_closure.csv across sessions) ==")
    deltas = []
    for label in LABELS:
        csv = RES / DIRS[label] / "sweep_closure.csv"
        if csv.exists():
            df = pd.read_csv(csv)
            if "closure_delta_nm" in df.columns:
                deltas += df["closure_delta_nm"].dropna().tolist()
                lines.append(f"  {label}: {len(df)} sweeps, "
                             f"abs max {df['closure_delta_nm'].abs().max():.0f} nm")
    deltas = np.array(deltas)
    lines.append(f"  all sessions: n={len(deltas)}, std={np.std(deltas):.1f} nm, "
                 f"IQR={np.percentile(deltas, 75) - np.percentile(deltas, 25):.1f} nm, "
                 f"p95 abs={np.percentile(np.abs(deltas), 95):.1f} nm")

    # A2 Type A check
    a2 = json.load(open(RES / DIRS["A2"] / "metrics.json"))
    lines.append(f"\nA2 mean-profile Ra u_A = "
                 f"{a2.get('mean_profile_Ra_nm_standard_uncertainty'):.2f} nm "
                 f"(half-range method, 2 kept revolutions)")
    a2t = pd.read_csv(RES / DIRS["A2"] / "profile_analysis.csv")
    by_sweep = a2t.groupby("sweep_index")["smoothed_profile_nm"].mean()
    lines.append(f"  A2 per-sweep mean heights: {[round(v, 1) for v in by_sweep]} nm")

    report = "\n".join(lines)
    print(report)
    (OUT / "coverage_check.txt").write_text(report + "\n")
    print("\nwrote coverage_check.txt")


if __name__ == "__main__":
    main()
