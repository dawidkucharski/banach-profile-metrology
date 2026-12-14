"""Leave-one-revolution-out closure-drift validation.

The overlap sector identifies the drift of the SAME revolution it
corrects (in-sample by construction); a 20-bin/20-bin split of that
sector extrapolates a 360-deg ramp from 20 deg of data and is dominated
by fit-noise amplification (micrometre-scale held-out errors, reported
separately). The meaningful cross-validation is at the sweep level:
each revolution's closure delta is predicted from the other revolutions
of the same session (LOO) and the prediction error quantifies whether
session-level drift structure exists.

Outputs: closure_loo.json/.txt
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
import recompute_bearing_ball_subset as R  # noqa: E402

DATA = HERE / "raw"
OUTDIR = HERE

SESSIONS = [
    ("A2", "bearing_ball_1_waxed7_repeat", {0, 1, 2, 4, 6}),
    ("A3", "bearing_ball_1_waxed7_s3", {0, 1, 6}),
    ("A4", "bearing_ball_1_waxed7_s4", {0, 5, 6}),
    ("A5", "bearing_ball_1_waxed7_s5", {0, 1, 6}),
    ("B1", "bearing_ball_2_waxed7", {0, 1, 6}),
    ("B2", "bearing_ball_2_waxed7_s2", {0, 1, 2, 6}),
    ("B3", "bearing_ball_2_waxed7_s3", {0, 1}),
    ("B4", "bearing_ball_2_waxed7_s4", {0, 6}),
]


def main() -> None:
    res, lines = {}, ["== LEAVE-ONE-REVOLUTION-OUT CLOSURE DRIFT (nm) =="]
    for label, folder_name, drops in SESSIONS:
        folder = DATA / folder_name
        phase = pd.read_csv(folder / "phase_sequence.csv",
                            usecols=["frame_index", "height_nm"])
        R.set_fps(20000)
        _, sweep_index, sweep_angle, angle_deg, useful = \
            R.build_geometry_from_log(phase["frame_index"].to_numpy(int),
                                      str(folder / "position_log.txt"))
        height = phase["height_nm"].to_numpy(np.float64).copy()
        cd = R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
        kept = ~np.isin(sweep_index, list(drops))
        deltas = {}
        for row in cd.to_dict("records"):
            sw = int(row["sweep_index"])
            if kept[sweep_index == sw].any():
                deltas[sw] = row["closure_delta_nm"]
        sweeps = sorted(deltas)
        d = np.array([deltas[s] for s in sweeps])
        loo_err = [deltas[s] - np.mean([deltas[t] for t in sweeps if t != s])
                   for s in sweeps]
        res[label] = {
            "deltas_nm": {str(s): round(deltas[s], 1) for s in sweeps},
            "median_abs_delta": round(float(np.median(np.abs(d))), 1),
            "loo_median_abs_err": round(float(np.median(np.abs(loo_err))), 1),
            "loo_rms_err": round(float(np.sqrt(np.mean(np.square(loo_err)))), 1),
            "n_sweeps": len(sweeps)}
        lines.append(f"  {label}: {len(sweeps)} kept sweeps; median |delta| "
                     f"{res[label]['median_abs_delta']} nm; LOO median |err| "
                     f"{res[label]['loo_median_abs_err']} nm (RMS "
                     f"{res[label]['loo_rms_err']} nm)")
    (OUTDIR / "closure_loo.json").write_text(json.dumps(res, indent=2))
    (OUTDIR / "closure_loo.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
