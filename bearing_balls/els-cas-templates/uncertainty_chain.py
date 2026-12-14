"""Phase E: Monte Carlo uncertainty propagation through the full
processing chain to the spectral inference quantities.

Per session, N trials perturb the inputs with the Type B assumptions:
  - height scale: relative sd 5% (Gaussian; the wavelength conversion
    uncertainty is ABSORBED here -- height_nm is the calibrated output,
    so wavelength and height scale are not double-counted),
  - stage-angle offset: sd 0.0003 deg (constant offset per trial),
  - per-frame angle jitter: sd 3e-4 deg,
  - residual closure drift: per-revolution random QUADRATIC ramp with
    sd 100 nm (the linear part of any drift is absorbed by the closure
    correction, so only the nonlinear residual contributes),
and the production chain (closure -> eccentricity fit -> global trend ->
harmonics 2..8 -> spline -> 0.5 deg binning) is rerun. Outputs per
session: Q_8 (coherent, orders 9..160), noise-corrected Q_8,
RONq/RONt/Ra, and the resulting Monte Carlo standard uncertainties.
One-at-a-time runs (A4) reconcile the Type B decomposition table.

Usage: MPLBACKEND=Agg python3 uncertainty_chain.py --workers 8 --trials 400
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
import reconstruct_radial_profile_sequence as P  # noqa: E402
import recompute_bearing_ball_subset as R  # noqa: E402

DATA = HERE / "data"
OUTDIR = HERE / "uncertainty"

SESSIONS = [
    ("A2", "bearing_ball_1_waxed7_repeat", {0, 1, 2, 4, 6}, 1),
    ("A3", "bearing_ball_1_waxed7_s3", {0, 1, 6}, 1),
    ("A4", "bearing_ball_1_waxed7_s4", {0, 5, 6}, 1),
    ("A5", "bearing_ball_1_waxed7_s5", {0, 1, 6}, 1),
    ("B1", "bearing_ball_2_waxed7", {0, 1, 6}, 2),
    ("B2", "bearing_ball_2_waxed7_s2", {0, 1, 2, 6}, 2),
    ("B3", "bearing_ball_2_waxed7_s3", {0, 1}, 2),
    ("B4", "bearing_ball_2_waxed7_s4", {0, 6}, 2),
]

K_LO, K_HI = 9, 160


def chain(folder: Path, drops: set, rng: np.random.Generator,
          scale: bool = True, offset: bool = True, jitter: bool = True,
          drift: bool = True) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        phase["frame_index"].to_numpy(int), str(folder / "position_log.txt"))
    keep = np.array([int(s) not in drops for s in sweep_index], dtype=bool)
    height = phase["height_nm"].to_numpy(np.float64).copy()
    if scale:
        height *= (1.0 + 0.05 * rng.normal())
    if offset:
        angle_deg = angle_deg + 0.0003 * rng.normal()
    if jitter:
        angle_deg = angle_deg + 3e-4 * rng.normal(size=angle_deg.size)
    if drift:
        for sw in np.unique(sweep_index):
            rows = np.nonzero(sweep_index == sw)[0]
            height[rows] += 100.0 * rng.normal() * (sweep_angle[rows] / 360.0) ** 2
    R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
    table, metrics = P.fit_ceramic_profile(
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
    mean = mean - np.nanmean(mean)
    # per-sweep binned profiles for the noise correction
    sweeps = {}
    for sw, g in frame.groupby("sweep_index"):
        _, m = P.binned_sweep_mean(g, "smoothed_profile_nm", bin_deg=0.5)
        sweeps[int(sw)] = m - np.nanmean(m)
    per_sw = np.vstack(list(sweeps.values()))
    return mean, per_sw, metrics


def spectral_stats(mean: np.ndarray, per_sw: np.ndarray) -> dict:
    m = per_sw.shape[0]
    nb = len(mean)
    cmean = np.fft.rfft(mean) / nb
    csweep = np.fft.rfft(per_sw, axis=1) / nb
    p_coh = 2.0 * np.abs(cmean[K_LO:K_HI + 1]) ** 2
    p_inc = (2.0 / m) * np.sum(np.abs(csweep[:, K_LO:K_HI + 1]) ** 2, axis=0)
    q_coh = float(p_coh.sum())
    q_inc = float(p_inc.sum())
    q_corr = float(np.maximum((m * p_coh - p_inc) / (m - 1.0), 0.0).sum())
    return {"Q_coh": q_coh, "Q_inc": q_inc, "Q_corr": q_corr,
            "RONq": float(np.sqrt(np.mean(mean ** 2))),
            "RONt": float(np.max(mean) - np.min(mean)),
            "Ra": float(np.mean(np.abs(mean)))}


def run_trials(args: tuple) -> dict:
    label, folder_name, drops, ball, trials, mode = args
    folder = DATA / folder_name
    vals = {k: [] for k in ("Q_coh", "Q_inc", "Q_corr", "RONq", "RONt", "Ra")}
    for i in range(trials):
        rng = np.random.default_rng(20261214 + 1000 * ball + i)
        if mode == "all":
            mean, per_sw, _ = chain(folder, drops, rng)
        elif mode == "scale":
            mean, per_sw, _ = chain(folder, drops, rng, offset=False,
                                    jitter=False, drift=False)
        elif mode == "offset":
            mean, per_sw, _ = chain(folder, drops, rng, scale=False,
                                    jitter=False, drift=False)
        elif mode == "jitter":
            mean, per_sw, _ = chain(folder, drops, rng, scale=False,
                                    offset=False, drift=False)
        elif mode == "drift":
            mean, per_sw, _ = chain(folder, drops, rng, scale=False,
                                    offset=False, jitter=False)
        else:
            mean, per_sw, _ = chain(folder, drops, rng, scale=False,
                                    offset=False, jitter=False, drift=False)
        s = spectral_stats(mean, per_sw)
        for k in vals:
            vals[k].append(s[k])
    out = {"session": label, "mode": mode, "trials": trials}
    for k, v in vals.items():
        arr = np.array(v)
        out[k] = {"mean": round(float(arr.mean()), 2),
                  "sd": round(float(arr.std(ddof=1)), 2)}
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--trials", type=int, default=400)
    args = ap.parse_args()
    OUTDIR.mkdir(exist_ok=True)
    jobs = [(s, f, d, b, args.trials, "all") for s, f, d, b in SESSIONS]
    jobs += [("A4", "bearing_ball_1_waxed7_s4", {0, 5, 6}, 1,
              args.trials, m) for m in ("scale", "offset", "jitter", "drift",
                                        "baseline")]
    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        rows = pool.map(run_trials, jobs)
    lines = ["== UNCERTAINTY CHAIN MC =="]
    for r in rows:
        if r["mode"] == "all":
            lines.append(f"  {r['session']} ({r['mode']}): Q_coh "
                         f"{r['Q_coh']['mean']} +/- {r['Q_coh']['sd']}; "
                         f"Q_corr {r['Q_corr']['mean']} +/- "
                         f"{r['Q_corr']['sd']}; RONq {r['RONq']['mean']} +/- "
                         f"{r['RONq']['sd']}; Ra {r['Ra']['mean']} +/- "
                         f"{r['Ra']['sd']}")
        else:
            lines.append(f"  A4 one-at-a-time {r['mode']}: RONq sd "
                         f"{r['RONq']['sd']} nm; Q_coh sd {r['Q_coh']['sd']}")
    (OUTDIR / "uncertainty_chain.json").write_text(json.dumps(rows, indent=2))
    (OUTDIR / "uncertainty_chain.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
