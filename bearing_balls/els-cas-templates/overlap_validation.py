"""Empirical closure-residual validation from the 360-400 deg overlap
sectors (Fujitsu execution copy).

Each raw sweep covers 400 deg, so the surface sector at sweep angles
0-40 deg is measured twice per revolution. The production pipeline
applies a linear closure ramp fitted to the median height difference
over these sectors, then fits per-sweep offsets, eccentricity and a
global linear trend on the 0-360 deg window and removes per-sweep
harmonics n=2..8. This script reproduces that residual definition
EXACTLY on the overlap rows (never used in production) and compares
the two measurements of the 0-40 deg sector in 1-deg bins: the RMS of
the per-bin differences is the empirical post-correction residual
mismatch.

Usage: MPLBACKEND=Agg python3 overlap_validation.py --workers 8
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
import recompute_bearing_ball_subset as R  # noqa: E402

DATA = HERE / "raw"
OUTDIR = HERE / "overlap"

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


def harmonic_columns(angle: np.ndarray, sweeps: np.ndarray, harmonics: int):
    """Design columns of R.remove_harmonics: constant + per-sweep n=2..N."""
    theta = np.deg2rad(angle)
    columns = [np.ones(len(angle))]
    for sweep in sorted(set(sweeps.tolist())):
        mask = (sweeps == sweep).astype(np.float64)
        for n in range(2, harmonics + 1):
            columns.append(mask * np.cos(n * theta))
            columns.append(mask * np.sin(n * theta))
    return np.column_stack(columns)


def session_job(args: tuple) -> dict:
    label, folder_name, drops = args
    folder = DATA / folder_name
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    frames = phase["frame_index"].to_numpy(int)
    height = phase["height_nm"].to_numpy(np.float64).copy()
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        frames, str(folder / "position_log.txt"))
    R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)

    kept = ~np.isin(sweep_index, list(drops))
    finite = np.isfinite(height)
    valid = kept & useful & finite
    theta_v = np.deg2rad(angle_deg[valid])
    vals = height[valid]
    sw_v = sweep_index[valid].astype(int)
    uniq = np.array(sorted(set(sw_v.tolist())), dtype=int)
    design = np.column_stack(
        [np.column_stack([sw_v == s for s in uniq]).astype(np.float64),
         np.cos(theta_v), np.sin(theta_v)])
    coef, *_ = np.linalg.lstsq(design, vals, rcond=None)
    offsets = {int(s): float(c) for s, c in zip(uniq, coef[:uniq.size])}
    cos_c, sin_c = float(coef[uniq.size]), float(coef[uniq.size + 1])
    ecc_v = (np.array([offsets[int(s)] for s in sw_v])
             + cos_c * np.cos(theta_v) + sin_c * np.sin(theta_v))
    residual_v = vals - ecc_v
    mean_v = float(np.nanmean(residual_v))
    residual_v = residual_v - mean_v
    order_v = np.arange(residual_v.size, dtype=np.float64)
    lin = np.polyfit(order_v, residual_v, 1)
    detrended_v = residual_v - np.polyval(lin, order_v)
    # harmonics 2..8 fit on the valid (0-360 deg) data
    harm_design_v = harmonic_columns(angle_deg[valid], sw_v, 8)
    hcoef, *_ = np.linalg.lstsq(harm_design_v, detrended_v, rcond=None)
    cleaned_v = detrended_v - harm_design_v @ hcoef

    # evaluate the SAME model on the 360-400 deg overlap rows
    over = kept & (~useful) & (sweep_angle >= 360.0) & finite
    ext_order = np.cumsum(valid) - 1.0           # position in the valid sequence
    theta_o = np.deg2rad(angle_deg[over])
    sw_o = sweep_index[over].astype(int)
    ecc_o = (np.array([offsets.get(int(s), 0.0) for s in sw_o])
             + cos_c * np.cos(theta_o) + sin_c * np.sin(theta_o))
    residual_o = height[over] - ecc_o - mean_v
    detrended_o = residual_o - np.polyval(lin, ext_order[over])
    harm_design_o = harmonic_columns(angle_deg[over], sw_o, 8)
    cleaned_o = detrended_o - harm_design_o @ hcoef

    edges = np.arange(0.0, 40.001, 1.0)
    per_sweep = []
    for sw in sorted(set(sw_v.tolist())):
        a_mask = valid & (sweep_index == sw) & (sweep_angle < 40.0)
        b_mask = over & (sweep_index == sw)
        if a_mask.sum() < 50 or b_mask.sum() < 50:
            continue
        bins_a = np.digitize(sweep_angle[a_mask], edges) - 1
        med_a = pd.Series(cleaned_v[a_mask[valid]]).groupby(bins_a).median()
        bins_b = np.digitize(sweep_angle[b_mask] - 360.0, edges) - 1
        med_b = pd.Series(cleaned_o[b_mask[over]]).groupby(bins_b).median()
        common = med_a.index.intersection(med_b.index)
        if len(common) < 20:
            continue
        delta = (med_b.loc[common] - med_a.loc[common]).to_numpy(float)
        per_sweep.append({
            "sweep": int(sw),
            "median_abs_nm": round(float(np.median(np.abs(delta))), 2),
            "mean_abs_nm": round(float(np.mean(np.abs(delta))), 2),
            "rms_nm": round(float(np.sqrt(np.mean(delta ** 2))), 2),
            "bias_nm": round(float(np.mean(delta)), 2),
            "n_bins": int(delta.size)})
    rms = np.array([r["rms_nm"] for r in per_sweep])
    out = {"session": label, "n_sweeps": int(rms.size),
           "per_sweep": per_sweep,
           "rms_mean_nm": round(float(rms.mean()), 1) if rms.size else None,
           "rms_median_nm": round(float(np.median(rms)), 1) if rms.size else None,
           "rms_p90_nm": round(float(np.percentile(rms, 90)), 1) if rms.size else None,
           "rms_max_nm": round(float(rms.max()), 1) if rms.size else None}
    (OUTDIR / f"{label}.json").write_text(json.dumps(out, indent=2))
    print(f"  {label}: {out['n_sweeps']} sweeps, overlap residual RMS "
          f"{out['rms_mean_nm']} nm (median {out['rms_median_nm']}, "
          f"p90 {out['rms_p90_nm']}, max {out['rms_max_nm']})", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    OUTDIR.mkdir(exist_ok=True)
    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        rows = pool.map(session_job, SESSIONS)
    (OUTDIR / "overlap_residual.json").write_text(json.dumps(
        {r["session"]: r for r in rows}, indent=2))


if __name__ == "__main__":
    main()
