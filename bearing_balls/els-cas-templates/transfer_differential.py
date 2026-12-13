"""Differential (paired-injection) post-decoding transfer operator (Fujitsu).

Implements the reviewer-requested estimator: for injected harmonic
s_k = A sin(k theta) around the baseline profile x,

    dy_k = (F(x + s_k) - F(x - s_k)) / 2

with F the complete implemented processing pipeline downstream of the EFM
decoding (injection point). Reports:
  - differential energy gain G_k^2 = RMS(dy_k)^2 / (A^2/2),
  - complex Fourier response H_jk = FFT(dy_k)[j] / FFT(s_k)[k]
    (diagonal phase + cross-order leakage),
  - amplitude sweep (20/100/250 nm) at orders 10, 20, 30,
  - session dependence (A4 baseline, A2 anomalous, B4).

Usage: MPLBACKEND=Agg python3 transfer_differential.py --workers 8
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
OUTDIR = HERE / "differential"

SESSIONS = [
    ("A4", "bearing_ball_1_waxed7_s4", {0, 5, 6}),
    ("A2", "bearing_ball_1_waxed7_repeat", {0, 1, 2, 4, 6}),
    ("B4", "bearing_ball_2_waxed7_s4", {0, 6}),
]


def full_chain_profile(folder: Path, drops: set, amp: float, order: int,
                       sign: float) -> np.ndarray:
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        phase["frame_index"].to_numpy(int), str(folder / "position_log.txt"))
    keep = np.array([int(s) not in drops for s in sweep_index], dtype=bool)
    height = phase["height_nm"].to_numpy(np.float64).copy()
    if amp:
        height += sign * amp * np.sin(order * np.deg2rad(angle_deg))
    R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
    table, _ = P.fit_ceramic_profile(
        height_nm=height[keep], angle_deg=angle_deg[keep],
        sweep_index=sweep_index[keep].astype(int), useful_mask=useful[keep],
        spline_degrees_of_freedom=20)
    residual = table["detrended_residual_nm"].to_numpy(np.float64)
    cleaned = R.remove_harmonics(residual, table["angle_deg"].to_numpy(np.float64),
                                 table["sweep_index"].to_numpy(int), 8)
    smoothed = P.robust_spline_smooth(cleaned, degrees_of_freedom=20)
    smoothed -= np.nanmean(smoothed)
    frame = pd.DataFrame({"angle_deg": table["angle_deg"],
                          "sweep_index": table["sweep_index"],
                          "smoothed_profile_nm": smoothed})
    _, mean = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
    return mean - np.nanmean(mean)


def run_order(session: tuple, order: int, amp: float) -> dict:
    label, folder_name, drops = session
    t0 = time.time()
    folder = DATA / folder_name
    yp = full_chain_profile(folder, drops, amp, order, +1.0)
    ym = full_chain_profile(folder, drops, amp, order, -1.0)
    dy = (yp - ym) / 2.0
    n = len(dy)
    gain2 = float(np.mean(dy ** 2)) / (amp ** 2 / 2.0)
    spec = np.fft.fft(dy) / n
    s_k = amp / (2j)                          # FFT coefficient of A sin(k t)
    H = spec / s_k
    diag = H[order]
    side = np.concatenate([H[2:order], H[order + 1:161]])
    leakage = float(np.sum(np.abs(side) ** 2) / max(np.abs(H[order]) ** 2, 1e-30))
    Hrow = [[round(float(z.real), 6), round(float(z.imag), 6)]
            for z in H[2:161]]
    out = {"session": label, "order": order, "amp_nm": amp,
           "gain2": round(gain2, 4), "gain": round(np.sqrt(max(gain2, 0.0)), 4),
           "H_kk_real": round(float(diag.real), 4),
           "H_kk_imag": round(float(diag.imag), 4),
           "phase_deg": round(float(np.angle(diag, deg=True)), 2),
           "leakage_rel": round(leakage, 4),
           "H_row_2_160": Hrow,
           "wall_s": round(time.time() - t0, 1)}
    (OUTDIR / label / f"k{order:03d}_a{amp:.0f}.json").write_text(
        json.dumps(out))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    for label, _, _ in SESSIONS:
        (OUTDIR / label).mkdir(parents=True, exist_ok=True)

    todo = []
    for sess in SESSIONS:
        done = {f.stem for f in (OUTDIR / sess[0]).glob("*.json")}
        for k in range(2, 161):
            if f"k{k:03d}_a100" not in done:
                todo.append((sess, k, 100.0))
        for k in (10, 20, 30):
            for a in (20.0, 250.0):
                if f"k{k:03d}_a{a:.0f}" not in done:
                    todo.append((sess, k, a))
    print(f"{len(todo)} differential configurations, "
          f"{args.workers} workers", flush=True)

    from multiprocessing import Pool
    t0 = time.time()
    with Pool(args.workers) as pool:
        for out in pool.starmap(run_order, todo):
            print(f"  {out['session']} k{out['order']:03d} a{out['amp_nm']:.0f}: "
                  f"gain={out['gain']:.3f} phase={out['phase_deg']:.1f}deg "
                  f"leak={out['leakage_rel']:.3f} in {out['wall_s']:.0f}s",
                  flush=True)
    print(f"finished in {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
