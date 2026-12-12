"""Campaign-wide transfer operator, per-session workers (Fujitsu execution copy).

One worker process per session; the phase sequence is loaded once and all
orders are injected in memory, avoiding repeated 38 MB CSV reads.

Usage:
  MPLBACKEND=Agg python3 transfer_all_sessions.py --workers 8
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
import reconstruct_radial_profile_sequence as P  # noqa: E402
import recompute_bearing_ball_subset as R  # noqa: E402

DATA = HERE / "data"
OUTDIR = HERE / "partials_all"

SESSIONS = [
    ("A2", "bearing_ball_1_waxed7_repeat", {0, 1, 2, 4, 6}, 44.539839),
    ("A3", "bearing_ball_1_waxed7_s3", {0, 1, 6}, 57.831394),
    ("A4", "bearing_ball_1_waxed7_s4", {0, 5, 6}, 29.227838),
    ("A5", "bearing_ball_1_waxed7_s5", {0, 1, 6}, 30.875429),
    ("B1", "bearing_ball_2_waxed7", {0, 1, 6}, 30.143495),
    ("B2", "bearing_ball_2_waxed7_s2", {0, 1, 2, 6}, 20.536181),
    ("B3", "bearing_ball_2_waxed7_s3", {0, 1}, 31.954331),
    ("B4", "bearing_ball_2_waxed7_s4", {0, 6}, 24.582334),
]


def process_session(args: tuple) -> str:
    label, folder_name, drops, expect = args
    t0 = time.time()
    folder = DATA / folder_name
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        phase["frame_index"].to_numpy(int), str(folder / "position_log.txt"))
    keep = np.array([int(s) not in drops for s in sweep_index], dtype=bool)
    height0 = phase["height_nm"].to_numpy(np.float64)

    def chain(height: np.ndarray) -> dict:
        R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
        table, _ = P.fit_ceramic_profile(
            height_nm=height[keep], angle_deg=angle_deg[keep],
            sweep_index=sweep_index[keep].astype(int), useful_mask=useful[keep],
            spline_degrees_of_freedom=20)
        residual = table["detrended_residual_nm"].to_numpy(np.float64)
        cleaned = R.remove_harmonics(
            residual, table["angle_deg"].to_numpy(np.float64),
            table["sweep_index"].to_numpy(int), 8)
        smoothed = P.robust_spline_smooth(cleaned, degrees_of_freedom=20)
        smoothed -= np.nanmean(smoothed)
        frame = pd.DataFrame({"angle_deg": table["angle_deg"],
                              "sweep_index": table["sweep_index"],
                              "smoothed_profile_nm": smoothed})
        _, mean = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
        mean = mean - np.nanmean(mean)
        return {"mean_RONq": float(np.sqrt(np.nanmean(mean ** 2))),
                "mean_Ra": float(np.nanmean(np.abs(mean)))}

    base = chain(height0.copy())
    outdir = OUTDIR / label
    outdir.mkdir(parents=True, exist_ok=True)
    done = {f.stem for f in outdir.glob("k*.json")}
    n = 0
    for k in range(2, 161):
        if f"k{k:03d}" in done:
            continue
        height = height0 + 100.0 * np.sin(k * np.deg2rad(angle_deg))
        d = chain(height)
        gain = 2.0 * (d["mean_RONq"] ** 2 - base["mean_RONq"] ** 2) / 100.0 ** 2
        out = {"session": label, "order": k, "gain_RONq": round(gain, 4),
               "base_RONq": round(base["mean_RONq"], 4), "expected_RONq": expect}
        (outdir / f"k{k:03d}.json").write_text(json.dumps(out))
        n += 1
        if n % 20 == 0:
            print(f"  {label}: {n} orders done (last gain {gain:+.3f} at "
                  f"k={k})", flush=True)
    print(f"  {label}: finished {n} orders in {time.time()-t0:.0f}s "
          f"(base {base['mean_RONq']:.2f} vs expected {expect:.2f})",
          flush=True)
    return label


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    print(f"{args.workers} session workers", flush=True)
    t0 = time.time()
    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        for label in pool.imap_unordered(process_session, SESSIONS):
            print(f"  session {label} complete", flush=True)
    print(f"all sessions finished in {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
