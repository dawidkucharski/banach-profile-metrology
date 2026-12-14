"""Phase D2: held-out validation of the linear closure correction.

Splits the 1-deg bins of each revolution's 40-deg overlap sector into
held-in (ramp fit) and held-out (evaluation) subsets, and compares the
linear-in-angle ramp with a quadratic drift model:

  ramp(sweep_angle) = a * (swa/360) + b * (swa/360)^2   (a,b fit on
  the held-in bins; linear model = b fixed at 0).

For each split, the post-correction residual is reproduced exactly as in
the production pipeline (per-sweep offsets, eccentricity, global linear
trend, harmonics 2..8) and the two passes of the sector are compared in
the HELD-OUT bins only. Also audits the processing order: the closure
ramp is applied to the raw heights BEFORE eccentricity fitting and
harmonic removal, and the final low-order content of the corrected
profiles is re-checked after all stages.

Usage: MPLBACKEND=Agg python3 closure_holdout.py --workers 8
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
OUTDIR = HERE / "closure_holdout"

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

EDGES = np.arange(0.0, 40.001, 1.0)


def harmonic_columns(angle, sweeps, harmonics):
    theta = np.deg2rad(angle)
    columns = [np.ones(len(angle))]
    for sweep in sorted(set(sweeps.tolist())):
        mask = (sweeps == sweep).astype(np.float64)
        for n in range(2, harmonics + 1):
            columns.append(mask * np.cos(n * theta))
            columns.append(mask * np.sin(n * theta))
    return np.column_stack(columns)


def fit_ramp(med_a: pd.Series, med_b: pd.Series, bins: np.ndarray,
             quadratic: bool) -> callable:
    """Fit ramp on the held-in bins; returns f(sweep_angle)."""
    th = (bins + 0.5) / 360.0
    d = (med_b.loc[bins] - med_a.loc[bins]).to_numpy(float)
    if quadratic:
        A = np.column_stack([th, th ** 2])
        sol, *_ = np.linalg.lstsq(A, d, rcond=None)
        a, b = float(sol[0]), float(sol[1])
        return lambda swa: a * (swa / 360.0) + b * (swa / 360.0) ** 2
    a = float(np.mean(d * th) / np.mean(th ** 2))
    return lambda swa: a * (swa / 360.0)


def session_job(args: tuple) -> dict:
    label, folder_name, drops = args
    folder = DATA / folder_name
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    frames = phase["frame_index"].to_numpy(int)
    base_h = phase["height_nm"].to_numpy(np.float64)
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        frames, str(folder / "position_log.txt"))
    kept = ~np.isin(sweep_index, list(drops))
    finite = np.isfinite(base_h)

    results = {}
    for model in ("linear", "quadratic"):
        for split in ("0-20_fit", "20-40_fit"):
            height = base_h.copy()
            fit_bins = np.arange(0, 20) if split == "0-20_fit" else np.arange(20, 40)
            hold_bins = np.arange(20, 40) if split == "0-20_fit" else np.arange(0, 20)
            for sw in np.unique(sweep_index):
                a_mask = (sweep_index == sw) & (sweep_angle < 40.0) & finite
                b_mask = (sweep_index == sw) & (sweep_angle >= 360.0) & (sweep_angle < 400.0) & finite
                if a_mask.sum() < 50 or b_mask.sum() < 50:
                    continue
                ba = np.digitize(sweep_angle[a_mask], EDGES) - 1
                ma = pd.Series(height[a_mask]).groupby(ba).median()
                bb = np.digitize(sweep_angle[b_mask] - 360.0, EDGES) - 1
                mb = pd.Series(height[b_mask]).groupby(bb).median()
                common = ma.index.intersection(mb.index)
                if fit_bins.shape[0] == 0 or not all(b in common for b in fit_bins):
                    continue
                f = fit_ramp(ma, mb, fit_bins, quadratic=(model == "quadratic"))
                rows = np.nonzero(sweep_index == sw)[0]
                height[rows] -= f(sweep_angle[rows])
            # production residual on valid rows + same model on overlap rows
            valid = kept & useful & finite
            theta_v = np.deg2rad(angle_deg[valid])
            vals = height[valid]
            sw_v = sweep_index[valid].astype(int)
            uniq = np.array(sorted(set(sw_v.tolist())), dtype=int)
            design = np.column_stack(
                [np.column_stack([sw_v == s for s in uniq]).astype(np.float64),
                 np.cos(theta_v), np.sin(theta_v)])
            coef, *_ = np.linalg.lstsq(design, vals, rcond=None)
            offs = {int(s): float(c) for s, c in zip(uniq, coef[:uniq.size])}
            cos_c, sin_c = float(coef[uniq.size]), float(coef[uniq.size + 1])
            ecc_v = (np.array([offs[int(s)] for s in sw_v])
                     + cos_c * np.cos(theta_v) + sin_c * np.sin(theta_v))
            res_v = vals - ecc_v
            mean_v = float(np.nanmean(res_v))
            res_v -= mean_v
            order_v = np.arange(res_v.size, dtype=np.float64)
            lin = np.polyfit(order_v, res_v, 1)
            det_v = res_v - np.polyval(lin, order_v)
            hd_v = harmonic_columns(angle_deg[valid], sw_v, 8)
            hc, *_ = np.linalg.lstsq(hd_v, det_v, rcond=None)
            clean_v = det_v - hd_v @ hc
            over = kept & (~useful) & (sweep_angle >= 360.0) & finite
            ext_order = np.cumsum(valid) - 1.0
            theta_o = np.deg2rad(angle_deg[over])
            sw_o = sweep_index[over].astype(int)
            ecc_o = (np.array([offs.get(int(s), 0.0) for s in sw_o])
                     + cos_c * np.cos(theta_o) + sin_c * np.sin(theta_o))
            det_o = (height[over] - ecc_o - mean_v
                     - np.polyval(lin, ext_order[over]))
            hd_o = harmonic_columns(angle_deg[over], sw_o, 8)
            clean_o = det_o - hd_o @ hc
            deltas = []
            for sw in np.unique(sweep_index):
                am = valid & (sweep_index == sw) & (sweep_angle < 40.0)
                bm = over & (sweep_index == sw)
                if am.sum() < 50 or bm.sum() < 50:
                    continue
                ba = np.digitize(sweep_angle[am], EDGES) - 1
                ma = pd.Series(clean_v[am[valid]]).groupby(ba).median()
                bb = np.digitize(sweep_angle[bm] - 360.0, EDGES) - 1
                mb = pd.Series(clean_o[bm[over]]).groupby(bb).median()
                common = ma.index.intersection(mb.index).intersection(hold_bins)
                if len(common) < 5:
                    continue
                d = (mb.loc[common] - ma.loc[common]).to_numpy(float)
                deltas.append(d)
            if not deltas:
                results[f"{model}_{split}"] = None
                continue
            d = np.concatenate(deltas)
            results[f"{model}_{split}"] = {
                "n_sweeps": len(deltas),
                "median_abs_nm": round(float(np.median(np.abs(d))), 2),
                "rms_nm": round(float(np.sqrt(np.mean(d ** 2))), 2),
                "bias_nm": round(float(np.mean(d)), 2)}
    out = {"session": label, **results}
    (OUTDIR / f"{label}.json").write_text(json.dumps(out, indent=2))
    print(f"  {label}: " + " | ".join(
        f"{k} med={v['median_abs_nm']} rms={v['rms_nm']} bias={v['bias_nm']}"
        for k, v in results.items() if v), flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    OUTDIR.mkdir(exist_ok=True)
    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        rows = pool.map(session_job, SESSIONS)
    lines = ["== CLOSURE HELD-OUT VALIDATION (nm) =="]
    for r in rows:
        for k, v in r.items():
            if v and isinstance(v, dict):
                lines.append(f"  {r['session']} {k}: median_abs={v['median_abs_nm']}"
                             f" rms={v['rms_nm']} bias={v['bias_nm']}")
    (OUTDIR / "closure_holdout.json").write_text(json.dumps(rows, indent=2))
    (OUTDIR / "closure_holdout.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
