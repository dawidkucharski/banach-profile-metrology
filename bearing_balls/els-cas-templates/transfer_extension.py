"""Remote transfer-operator extension (Fujitsu execution copy).

Extends the measured transfer operator of the complete processing chain
beyond order 40 and checks amplitude linearity and phase response.
One full-chain evaluation per configuration; each result is written to a
partial JSON so that interrupted runs keep completed configurations.

Modes
-----
extension : orders 41..160, amplitude 100 nm, phase 0
linearity : orders 10, 20, 30 x amplitudes 20, 100, 250 nm, phase 0
phase     : orders 15, 30 x phases 0, 90 deg, amplitude 100 nm

Usage:
  MPLBACKEND=Agg python3 transfer_extension.py --mode extension --workers 12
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

A4_RAW = HERE / "a4" / "bearing_ball_1_waxed7_s4"
A4_DROPS = {0, 5, 6}
OUTDIR = HERE / "partials"


def full_chain(folder: Path, drops: set, harmonics: int = 8, dof: int = 20,
               close: bool = True, amp: float = 0.0, order: int = 12,
               phase_deg: float = 0.0) -> dict:
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        phase["frame_index"].to_numpy(int), str(folder / "position_log.txt"))
    keep = np.array([int(s) not in drops for s in sweep_index], dtype=bool)
    height = phase["height_nm"].to_numpy(np.float64).copy()
    if amp:
        height += amp * np.sin(order * np.deg2rad(angle_deg)
                               + np.deg2rad(phase_deg))
    if close:
        R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
    table, _ = P.fit_ceramic_profile(
        height_nm=height[keep], angle_deg=angle_deg[keep],
        sweep_index=sweep_index[keep].astype(int), useful_mask=useful[keep],
        spline_degrees_of_freedom=dof)
    if harmonics >= 2:
        residual = table["detrended_residual_nm"].to_numpy(np.float64)
        cleaned = R.remove_harmonics(residual, table["angle_deg"].to_numpy(np.float64),
                                     table["sweep_index"].to_numpy(int), harmonics)
        table["detrended_residual_nm"] = cleaned
    residual = table["detrended_residual_nm"].to_numpy(np.float64)
    smoothed = P.robust_spline_smooth(residual, degrees_of_freedom=dof)
    smoothed -= np.nanmean(smoothed)
    frame = pd.DataFrame({"angle_deg": table["angle_deg"],
                          "sweep_index": table["sweep_index"],
                          "smoothed_profile_nm": smoothed})
    _, mean = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
    mean = mean - np.nanmean(mean)
    return {
        "pooled_RONq": float(np.sqrt(np.nanmean(residual ** 2))),
        "pooled_Ra": float(np.nanmean(np.abs(smoothed))),
        "mean_RONq": float(np.sqrt(np.nanmean(mean ** 2))),
        "mean_Ra": float(np.nanmean(np.abs(mean))),
    }


def run_config(base: dict, amp: float, order: int, phase_deg: float) -> dict:
    t0 = time.time()
    d = full_chain(A4_RAW, A4_DROPS, amp=amp, order=order, phase_deg=phase_deg)
    dq2 = d["mean_RONq"] ** 2 - base["mean_RONq"] ** 2
    gain = 2.0 * dq2 / amp ** 2 if amp else float("nan")
    out = {"order": order, "amp_nm": amp, "phase_deg": phase_deg,
           "gain_RONq": round(gain, 4),
           "d_mean_Ra_nm": round(d["mean_Ra"] - base["mean_Ra"], 2),
           "d_mean_RONq_nm": round(d["mean_RONq"] - base["mean_RONq"], 2),
           "d_pooled_RONq_nm": round(d["pooled_RONq"] - base["pooled_RONq"], 2),
           "wall_s": round(time.time() - t0, 1)}
    tag = f"k{order:03d}_a{amp:.0f}_p{phase_deg:.0f}"
    (OUTDIR / f"{tag}.json").write_text(json.dumps(out))
    print(f"  {tag}: gain={out['gain_RONq']:+.4f} in {out['wall_s']:.0f}s",
          flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["extension", "linearity", "phase"],
                    default="extension")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    OUTDIR.mkdir(exist_ok=True)
    base = full_chain(A4_RAW, A4_DROPS, amp=0.0, order=12)
    print(f"base: mean_RONq={base['mean_RONq']:.2f} nm", flush=True)

    if args.mode == "extension":
        configs = [(100.0, k, 0.0) for k in range(41, 161)]
    elif args.mode == "linearity":
        configs = [(a, k, 0.0) for k in (10, 20, 30) for a in (20.0, 100.0, 250.0)]
    else:  # phase
        configs = [(100.0, k, ph) for k in (15, 30) for ph in (0.0, 90.0)]

    done = {f.stem for f in OUTDIR.glob("*.json")}
    todo = [(a, k, p) for a, k, p in configs
            if f"k{k:03d}_a{a:.0f}_p{p:.0f}" not in done]
    print(f"{args.mode}: {len(todo)} configurations, "
          f"{args.workers} workers", flush=True)

    from multiprocessing import Pool
    t0 = time.time()
    with Pool(args.workers) as pool:
        for a, k, p in todo:
            pool.apply_async(run_config, (base, a, k, p))
        pool.close()
        pool.join()
    print(f"finished in {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
