"""Per-input Type B contributions for session A4 (reviewer check).

Runs the exact Monte Carlo model of compute_descriptor_uncertainty.py with
each Type B input switched on alone, so the dominant contributor can be
identified. Comparison against the simple multiplicative expectation
u_scale(q) = 0.05 * q for the amplitude descriptors.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import compute_descriptor_uncertainty as CDU  # noqa: E402

FOLDER = PROJECT / "results/bearing_ball_profile_analysis/bearing_ball_1_waxed7_s4_auto_h8_close"
N_MC = 2000
SEED = 20261208

KEYS = [
    "mean_profile_roundness_RONt_nm",
    "mean_profile_roundness_RONq_nm",
    "mean_profile_Ra_nm",
    "roundness_RONt_nm",
]


def run_mc(scale_u: float, angle_u: float, jitter_u: float, drift_u: float,
           rng) -> dict:
    table = pd.read_csv(FOLDER / "profile_analysis.csv")
    res = table["detrended_residual_nm"].to_numpy(np.float64)
    sm = table["smoothed_profile_nm"].to_numpy(np.float64)
    angle = table["angle_deg"].to_numpy(np.float64)
    sweep = table["sweep_index"].to_numpy(np.int64)

    samples = {k: [] for k in KEYS}
    for _ in range(N_MC):
        scale = float(rng.normal(1.0, scale_u))
        delta = float(rng.normal(0.0, angle_u))
        jitter = rng.normal(0.0, jitter_u, size=angle.shape)
        angle_pert = (angle + delta + jitter) % 360.0
        res_p = res * scale
        sm_p = sm * scale
        for sw in np.unique(sweep):
            rows = np.nonzero(sweep == sw)[0]
            drift = float(rng.normal(0.0, drift_u))
            ramp = drift * (angle[rows] - float(np.min(angle[rows]))) / 360.0
            res_p[rows] += ramp
            sm_p[rows] += ramp
        values = CDU.descriptors_of(res_p, sm_p, angle_pert, sweep)
        for k in KEYS:
            samples[k].append(values[k])
    return {k: float(np.std(v)) for k, v in samples.items()}


def main() -> None:
    rng = np.random.default_rng(SEED)
    wave_u = 1.0 / 532.0  # wavelength alone (multiplicative, 0.188 %)

    configs = {
        "height scale 5% only": (0.05, 0.0, 0.0, 0.0),
        "wavelength 1 nm only": (wave_u, 0.0, 0.0, 0.0),
        "angle offset 0.0003 deg only": (0.0, 0.0003, 0.0, 0.0),
        "angle jitter 0.0003 deg only": (0.0, 0.0, 0.0003, 0.0),
        "closure drift 100 nm/rev only": (0.0, 0.0, 0.0, 100.0),
        "all combined": (np.sqrt(0.05**2 + wave_u**2), 0.0003, 0.0003, 100.0),
    }

    results = {}
    for name, cfg in configs.items():
        results[name] = run_mc(*cfg, rng)

    print(f"{'Type B input':32s} "
          + "".join(f"{k.split('_')[-2] if 'mean' in k else 'pooled_'+k.split('_')[-2]:>11s}" for k in KEYS))
    # simpler fixed-width header
    header = ["mean RONt", "mean RONq", "mean Ra", "pooled RONt"]
    print(f"{'Type B input':32s}" + "".join(f"{h:>12s}" for h in header))
    for name in configs:
        row = results[name]
        print(f"{name:32s}" + "".join(f"{row[k]:12.2f}" for k in KEYS))

    # multiplicative expectation 0.05 * descriptor value
    metrics = json.load(open(FOLDER / "metrics.json"))
    print()
    print("Measured descriptor values (nm) and expected 5% scale contribution:")
    for k, label in zip(KEYS, header):
        val = float(metrics[k])
        print(f"  {label:12s} value = {val:8.2f} | 0.05*value = {0.05*val:7.2f} "
              f"| total u_B (stored) = {results['all combined'][k]:.2f}")

    # rounding check vs stored budget
    stored = json.load(open(FOLDER / "uncertainty_budget.json"))
    print()
    print("Stored budget (unrounded):")
    for k in KEYS:
        s = stored[k]
        print(f"  {k:36s} u_A={s['u_A_nm']:.3f} u_B={s['u_B_mc_nm']:.3f} "
              f"u_c={s['u_c_nm']:.3f} U(k=2)={s['U95_k2_nm']:.2f}")


if __name__ == "__main__":
    main()
