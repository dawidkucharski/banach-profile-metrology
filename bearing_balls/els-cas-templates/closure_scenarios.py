"""Closure-drift residual uncertainty scenarios (Fujitsu execution copy).

Reviewer Major comment 4: test residual-drift assumptions of
25 / 50 / 100 / 250 / 500 / 1000 nm per revolution for all eight
sessions and report the Type B contribution to the mean-profile Ra.

Each (session, scenario) task runs 1000 Monte Carlo perturbations:
height scale (5% + wavelength combined), stage-angle offset and
per-frame jitter, plus a per-sweep linear ramp with the scenario
standard deviation.

Usage: MPLBACKEND=Agg python3 closure_scenarios.py --workers 8
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
import compute_descriptor_uncertainty as C  # noqa: E402

DATA = HERE / "data"
OUTDIR = HERE / "closure_scenarios"

SESSIONS = [
    ("A2", "bearing_ball_1_waxed7_repeat_auto_h8_close"),
    ("A3", "bearing_ball_1_waxed7_s3_auto_h8_close"),
    ("A4", "bearing_ball_1_waxed7_s4_auto_h8_close"),
    ("A5", "bearing_ball_1_waxed7_s5_auto_h8_close"),
    ("B1", "bearing_ball_2_waxed7_auto_h8_close"),
    ("B2", "bearing_ball_2_waxed7_s2_auto_h8_close"),
    ("B3", "bearing_ball_2_waxed7_s3_auto_h8_close"),
    ("B4", "bearing_ball_2_waxed7_s4_auto_h8_close"),
]
SCENARIOS = (25.0, 50.0, 100.0, 250.0, 500.0, 1000.0)
TRIALS = 1000


def run_session(args: tuple) -> dict:
    label, folder_name = args
    t0 = time.time()
    table = pd.read_csv(DATA / folder_name / "profile_analysis.csv")
    res = table["detrended_residual_nm"].to_numpy(np.float64)
    sm = table["smoothed_profile_nm"].to_numpy(np.float64)
    angle = table["angle_deg"].to_numpy(np.float64)
    sweep = table["sweep_index"].to_numpy(np.int64)
    u_scale = float(np.sqrt(0.05 ** 2 + (1.0 / 532.0) ** 2))
    out = {}
    for u_closure in SCENARIOS:
        rng = np.random.default_rng(20261213 + int(u_closure) + 1000 * len(label))
        vals = np.empty(TRIALS)
        for i in range(TRIALS):
            scale = float(rng.normal(1.0, u_scale))
            angle_pert = (angle + float(rng.normal(0.0, 0.0003))
                          + rng.normal(0.0, 0.0003, size=angle.shape)) % 360.0
            res_p = res * scale
            sm_p = sm * scale
            for sw in np.unique(sweep):
                rows = np.nonzero(sweep == sw)[0]
                ramp = (float(rng.normal(0.0, u_closure))
                        * (angle[rows] - np.min(angle[rows])) / 360.0)
                res_p[rows] += ramp
                sm_p[rows] += ramp
            vals[i] = C.descriptors_of(res_p, sm_p, angle_pert, sweep)[
                "mean_profile_Ra_nm"]
        out[str(int(u_closure))] = {
            "u_B_Ra_nm": round(float(np.std(vals)), 2),
            "p2_5_nm": round(float(np.percentile(vals, 2.5)), 2),
            "p97_5_nm": round(float(np.percentile(vals, 97.5)), 2)}
        print(f"  {label} u_closure={u_closure:5.0f}: "
              f"u_B={np.std(vals):.2f} nm", flush=True)
    result = {"session": label, "trials": TRIALS,
              "wall_s": round(time.time() - t0, 1), "scenarios": out}
    (OUTDIR / f"{label}.json").write_text(json.dumps(result, indent=2))
    return result


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    OUTDIR.mkdir(parents=True, exist_ok=True)
    todo = [s for s in SESSIONS if not (OUTDIR / f"{s[0]}.json").exists()]
    print(f"{len(todo)} sessions x {len(SCENARIOS)} scenarios, "
          f"{TRIALS} trials, {args.workers} workers", flush=True)
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(args.workers) as pool:
        for _ in pool.imap_unordered(run_session, todo):
            pass
    print(f"finished in {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
