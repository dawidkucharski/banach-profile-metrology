"""Recompute descriptors and figures for a sweep subset of the bearing-ball run.

Usage:
  PYTHONPATH=src .venv/bin/python scripts/recompute_bearing_ball_subset.py \
      --out results/bearing_ball_profile_analysis/bearing_ball_1_no_sweep0 \
      --drop-sweeps 0
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

sys.path.insert(0, str(Path(__file__).resolve().parent))

import reconstruct_radial_profile_sequence as P  # noqa: E402

FPS = 19997  # frames per 400-degree sweep (default for the 5-sweep runs)


def set_fps(fps: int) -> None:
    global FPS
    FPS = fps


def pearson_at_lag(a: np.ndarray, b: np.ndarray, lag: int) -> float:
    """Pearson correlation of a[j] vs b[j+lag] over the overlap."""
    if lag >= 0:
        ov_a = a[: len(a) - lag] if lag else a
        ov_b = b[lag:]
    else:
        ov_a = a[-lag:]
        ov_b = b[: len(b) + lag]
    n = min(len(ov_a), len(ov_b))
    if n < 100:
        return np.nan
    x = ov_a[:n] - np.mean(ov_a[:n])
    y = ov_b[:n] - np.mean(ov_b[:n])
    den = np.sqrt(np.sum(x**2) * np.sum(y**2))
    return float(np.sum(x * y) / den) if den > 0 else np.nan


def remove_harmonics(residual: np.ndarray, angle_deg: np.ndarray, sweeps: np.ndarray,
                     harmonics: int) -> np.ndarray:
    """Per-sweep removal of rotation harmonics n=2..N from the residual."""
    theta = np.deg2rad(angle_deg)
    columns = [np.ones(len(residual))]
    for sweep in sorted(set(sweeps.tolist())):
        mask = (sweeps == sweep).astype(np.float64)
        for n in range(2, harmonics + 1):
            columns.append(mask * np.cos(n * theta))
            columns.append(mask * np.sin(n * theta))
    design = np.column_stack(columns)
    coefficients, *_ = np.linalg.lstsq(design, residual, rcond=None)
    return residual - design @ coefficients


def estimate_slip_shift_on_residual(values: np.ndarray, angles: np.ndarray, p: int,
                                    corr_values: np.ndarray | None = None,
                                    k: int = 1500, max_lag: int = 800) -> tuple[float, float]:
    """Estimate (angular shift deg, level step) of the slip at table row p.

    The angular shift is found by cross-correlating locally-detrended profile
    segments of corr_values (surface-dominated series, e.g. harmonic-cleaned);
    the level step is the mean difference over the correlation-aligned overlap
    of the RAW values series (robust to slow content)."""
    if corr_values is None:
        corr_values = values
    if p < k + 50 or p > len(values) - k - 50:
        return np.nan, np.nan

    def seg(arr, sl):
        vals = np.asarray(arr[sl], dtype=np.float64).copy()
        x = np.arange(len(vals), dtype=np.float64)
        coeff = np.polyfit(x, vals, 1)
        return vals - np.polyval(coeff, x)

    before_c = seg(corr_values, slice(p - k, p - 10))
    after_c = seg(corr_values, slice(p + 10, p + 10 + k))
    if after_c.size > before_c.size:
        after_c = after_c[: before_c.size]
    best_r, best_lag = -2.0, 0
    for lag in range(-max_lag, max_lag + 1, 4):
        r = pearson_at_lag(after_c, before_c, lag)
        if np.isfinite(r) and r > best_r:
            best_r, best_lag = r, lag
    if best_r < 0.75:
        return np.nan, np.nan
    # level step: LOCAL junction medians of the raw series (the slip step is a
    # local level jump; wide-overlap means are biased by the curvature of the
    # slow residual content interacting with the correlation lag)
    before_raw = np.nanmedian(values[p - 50:p - 10])
    after_raw = np.nanmedian(values[p + 10:p + 50])
    step = float(after_raw - before_raw)
    if abs(step) > 600.0:
        return np.nan, np.nan
    return float(best_lag * 400.0 / FPS), step


def overlap_closure_delta(angle_start: np.ndarray, height_start: np.ndarray,
                          angle_end: np.ndarray, height_end: np.ndarray) -> float:
    """Closure drift of one revolution from the 360-400 deg overlap.

    The measurement protocol sweeps 400 deg per revolution, so the surface
    sector at sweep angles 0-40 deg is measured twice: at the beginning and at
    the end of the revolution. The median height difference over the paired
    1-deg bins is the total level drift accumulated during the revolution.
    """
    deltas = []
    for edge in np.arange(0.0, 360.0, 1.0):
        x = height_start[(angle_start >= edge) & (angle_start < edge + 1.0)]
        y = height_end[(angle_end >= edge) & (angle_end < edge + 1.0)]
        if x.size >= 10 and y.size >= 10:
            deltas.append(float(np.median(y) - np.median(x)))
    if not deltas:
        return np.nan
    return float(np.median(deltas))


def apply_overlap_closure(height_nm: np.ndarray, sweep_index: np.ndarray,
                          sweep_angle_deg: np.ndarray, angle_deg: np.ndarray) -> pd.DataFrame:
    """Close each revolution using its 360-400 deg overlap measurement.

    Subtracts a linear-in-angle ramp ``delta * sweep_angle/360`` from the
    heights of every sweep, so the revolution closes on itself (the profile at
    the end of the revolution matches the same surface sector at its start).
    The ramp is the slow level drift accumulated over one revolution; the
    per-sweep offsets of the eccentricity fit absorb its mean, so the residual
    keeps zero sweep means.
    """
    rows = []
    for sw in np.unique(sweep_index):
        sw = int(sw)
        mask0 = (sweep_index == sw) & (sweep_angle_deg < 40.0)
        mask1 = (sweep_index == sw) & (sweep_angle_deg >= 360.0) & (sweep_angle_deg < 400.0)
        if mask0.sum() < 100 or mask1.sum() < 100:
            continue
        delta = overlap_closure_delta(
            angle_deg[mask0], height_nm[mask0], angle_deg[mask1], height_nm[mask1])
        if not np.isfinite(delta):
            continue
        sweep_rows = np.nonzero(sweep_index == sw)[0]
        ramp = sweep_angle_deg[sweep_rows] / 360.0
        height_nm[sweep_rows] -= delta * ramp
        rows.append({"sweep_index": sw, "closure_delta_nm": round(float(delta), 1)})
    return pd.DataFrame(rows)


def build_geometry(frame_index: np.ndarray, wavelength_nm: float = 532.0):
    angle_step = 400.0 / FPS
    sweep_index = frame_index // FPS
    sweep_angle = (frame_index % FPS) * angle_step
    angle_deg = (frame_index * angle_step) % 360.0
    useful = sweep_angle < 360.0
    return angle_step, sweep_index, sweep_angle, angle_deg, useful


def build_geometry_from_log(frame_index: np.ndarray, log_path: str):
    """Geometry from the measured stage positions (the continuous rotation).

    The ``position_deg`` column of ``1channel_time1.txt`` is the interpolated
    stage angle at the true exposure time of each frame; it is the
    authoritative continuous angle sequence. Using it (instead of an assumed
    frames-per-sweep constant) guarantees the images are analysed in the
    actual rotation order, sweep boundaries included.
    """
    positions: dict[int, float] = {}
    with open(log_path, encoding="utf-8") as handle:
        next(handle)
        for line in handle:
            parts = line.strip().split(";")
            channel, frame = parts[0].split()
            positions[int(frame)] = float(parts[4])
    pos = np.array([positions.get(int(f), np.nan) for f in frame_index], dtype=np.float64)
    if not np.all(np.isfinite(pos)):
        missing = int(np.sum(~np.isfinite(pos)))
        raise ValueError(f"position log is missing angles for {missing} frames")
    sweep_index = np.floor(pos / 400.0).astype(int)
    sweep_angle = pos - sweep_index * 400.0
    angle_deg = pos % 360.0
    useful = sweep_angle < 360.0
    steps = np.diff(pos)
    angle_step = float(np.median(steps[steps > 0])) if np.any(steps > 0) else 400.0 / FPS
    return angle_step, sweep_index, sweep_angle, angle_deg, useful


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--in", dest="input", default="results/bearing_ball_profile_analysis/bearing_ball_1")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--drop-sweeps", default="", help="Comma-separated sweep indices to exclude (e.g. 0)")
    parser.add_argument("--label", default="bearing_ball_1")
    parser.add_argument("--harmonics", type=int, default=0, help="Remove per-sweep rotation harmonics n=2..N from the residual (orbit-shape cleaning).")
    parser.add_argument("--slips-csv", default="", help="CSV with slip frames (columns: frame, verdict) from the jump validation.")
    parser.add_argument("--stitch-slips", type=int, default=0,
                        help="Stitch real slips by angular re-registration: use all REAL rows from --slips-csv (-1 = all).")
    parser.add_argument("--fps", type=int, default=FPS,
                        help="Frames per 400-degree sweep (default: 19997; 7-sweep run uses 20000).")
    parser.add_argument("--log", default="",
                        help="Path to 1channel_time1.txt: derive sweep/angle geometry from the measured stage positions (continuous rotation order).")
    parser.add_argument("--close-overlap", action="store_true",
                        help="Close each revolution using its 360-400 deg overlap (requires --log).")
    args = parser.parse_args()

    set_fps(args.fps)
    drop = {int(x) for x in args.drop_sweeps.split(",") if x.strip()}
    args.out.mkdir(parents=True, exist_ok=True)

    phase = pd.read_csv(Path(args.input) / "phase_sequence.csv", usecols=["frame_index", "height_nm", "epsilon_unwrapped", "epsilon_wrapped"])
    frame_index = phase["frame_index"].to_numpy(dtype=int)
    if args.log:
        angle_step, sweep_index, sweep_angle, angle_deg, useful = build_geometry_from_log(frame_index, args.log)
        set_fps(int(round(400.0 / angle_step)))
        sweep_limit = int(np.max(sweep_index)) + 1
        print(f"geometry from log: {len(frame_index)} frames, {sweep_limit} sweeps, "
              f"angle step {angle_step:.5f} deg", flush=True)
    else:
        angle_step, sweep_index, sweep_angle, angle_deg, useful = build_geometry(frame_index)
        sweep_limit = 5

    keep = np.array([int(s) not in drop and int(s) < sweep_limit for s in sweep_index], dtype=bool)
    height = phase["height_nm"].to_numpy(dtype=np.float64)
    epsilon_unwrapped = phase["epsilon_unwrapped"].to_numpy(dtype=np.float64)

    if args.close_overlap:
        if not args.log:
            raise SystemExit("--close-overlap requires --log (needs the 400-deg sweep geometry)")
        closure = apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
        closure.to_csv(args.out / "sweep_closure.csv", index=False)
        metrics_closure = {"closure_delta_nm_abs_max": float(closure["closure_delta_nm"].abs().max()) if len(closure) else np.nan}
        print(f"overlap closure applied to {len(closure)} sweeps, "
              f"max |delta| {metrics_closure['closure_delta_nm_abs_max']:.0f} nm", flush=True)
    else:
        metrics_closure = {}

    table, metrics = P.fit_ceramic_profile(
        height_nm=height[keep],
        angle_deg=angle_deg[keep],
        sweep_index=sweep_index[keep].astype(int),
        useful_mask=useful[keep],
        spline_degrees_of_freedom=20,
    )

    if args.harmonics >= 2:
        residual = table["detrended_residual_nm"].to_numpy(dtype=np.float64)
        theta = table["angle_deg"].to_numpy(dtype=np.float64)
        sweeps = table["sweep_index"].to_numpy(dtype=int)
        cleaned = remove_harmonics(residual, theta, sweeps, args.harmonics)
        table["detrended_residual_nm"] = cleaned
        metrics["harmonics_removed_n"] = float(args.harmonics)

    # optional: stitch real slips on the harmonic-CLEANED residual, per sweep.
    # The ball spins about its own axis at a slip (the mounting/rim geometry is
    # unchanged), so the surface features are re-registered by the slip
    # rotation. Corrections never cross a sweep boundary and the transient rows
    # at the slip are blended, so the per-sweep structure stays intact.
    stitch_log: list[dict] = []
    slip_frame_shift: dict[int, float] = {}
    if args.stitch_slips:
        slips = pd.read_csv(args.slips_csv)
        if "verdict" in slips.columns:
            slips = slips[slips.verdict == "REAL"]
        slip_frames = [int(f) for f in sorted(slips["frame"].to_numpy())]
        if args.stitch_slips > 0:
            slip_frames = slip_frames[: args.stitch_slips]
        valid_full = useful[keep] & np.isfinite(height[keep])
        table["frame_index"] = frame_index[keep][valid_full]
        frames_in_table = table["frame_index"].to_numpy(dtype=int)
        res = table["detrended_residual_nm"].to_numpy(dtype=np.float64)
        ang = table["angle_deg"].to_numpy(dtype=np.float64)
        sweeps = table["sweep_index"].to_numpy(dtype=int)
        for f in slip_frames:
            rows = np.nonzero(frames_in_table == f)[0]
            if rows.size == 0:
                stitch_log.append({"frame": int(f), "stitched": False})
                continue
            p = int(rows[0])
            shift_deg, step = estimate_slip_shift_on_residual(res, ang, p)
            if not np.isfinite(shift_deg):
                stitch_log.append({"frame": int(f), "stitched": False})
                continue
            sweep_rows = np.nonzero(sweeps == sweeps[p])[0]
            end = int(sweep_rows[-1])
            if p + 8 > end:
                stitch_log.append({"frame": int(f), "stitched": False})
                continue
            res[p:end + 1] -= step
            ang[p:end + 1] = (ang[p:end + 1] + shift_deg) % 360.0
            # blend the slip transient rows into the stitched continuity
            v0, v1 = float(res[p - 4]), float(res[p + 4])
            for j in range(-3, 4):
                res[p + j] = v0 + (v1 - v0) * (j + 3) / 6.0
            stitch_log.append({"frame": int(f), "stitched": True,
                               "shift_deg": round(shift_deg, 2), "step_nm": round(step, 1)})
            slip_frame_shift[int(f)] = shift_deg
        table["detrended_residual_nm"] = res
        table["angle_deg"] = ang
        stitched_n = sum(1 for s in stitch_log if s["stitched"])
        shifts = [s["shift_deg"] for s in stitch_log if s["stitched"]]
        print(f"stitched {stitched_n}/{len(slip_frames)} slips "
              f"(median shift {np.nanmedian(shifts) if shifts else np.nan:.1f} deg)", flush=True)

    # final descriptors from the (cleaned, stitched) residual
    residual = table["detrended_residual_nm"].to_numpy(dtype=np.float64)
    smoothed = P.robust_spline_smooth(residual, degrees_of_freedom=20)
    smoothed -= float(np.nanmean(smoothed))
    table["smoothed_profile_nm"] = smoothed
    metrics["roundness_RONt_nm"] = float(np.nanmax(residual) - np.nanmin(residual))
    metrics["roundness_RONq_nm"] = float(np.sqrt(np.nanmean(residual**2)))
    metrics.update(P.profile_metrics(smoothed, prefix="profile_smoothed"))
    metrics.update(P.banach_profile_descriptors(smoothed))
    sweep_metrics = P.sweep_descriptor_rows(table, model="ceramic-roundness")
    metrics.update(P.uncertainty_from_sweeps(sweep_metrics))

    # Sweep-averaged (mean) profile descriptors: the revolutions measure the
    # same surface, so bin-averaging them suppresses non-repeatable content
    # (slip transients, spindle noise) — standard revolution-averaging in
    # roundness metrology. Reported ADDITIVELY as mean_profile_*; the pooled
    # descriptors above remain unchanged for transparency.
    def mean_profile_descriptors(profile: np.ndarray) -> dict:
        profile = np.asarray(profile, dtype=np.float64)
        out: dict = {}
        out.update(P.profile_metrics(profile, prefix="mean_profile"))
        finite = profile[np.isfinite(profile)]
        if finite.size >= 2:
            centred = finite - float(np.mean(finite))
            gradient = np.gradient(centred, 0.5)
            total_variation = float(np.sum(np.abs(np.diff(centred))))
            l2 = float(np.sqrt(np.mean(centred**2)))
            gradient_seminorm = float(np.sqrt(np.mean(gradient**2)))
            out.update({
                "mean_profile_roundness_RONt_nm": float(np.max(centred) - np.min(centred)),
                "mean_profile_roundness_RONq_nm": float(np.sqrt(np.mean(centred**2))),
                "mean_profile_banach_l1_mean_nm": float(np.mean(np.abs(centred))),
                "mean_profile_banach_l2_rms_nm": l2,
                "mean_profile_banach_linf_nm": float(np.max(np.abs(centred))),
                "mean_profile_banach_bv_total_variation_nm": total_variation,
                "mean_profile_banach_bv_total_variation_density_nm_per_bin": total_variation / max(1.0, float(centred.size - 1)),
                "mean_profile_banach_w12_gradient_seminorm_nm_per_bin": gradient_seminorm,
                "mean_profile_banach_w12_norm_nm": float(np.sqrt(l2**2 + gradient_seminorm**2)),
            })
        return out

    angle_centres, mean_profile = P.binned_sweep_mean(table, "smoothed_profile_nm", bin_deg=0.5)
    mean_profile = mean_profile - float(np.nanmean(mean_profile))
    mean_metrics = mean_profile_descriptors(mean_profile)
    metrics.update(mean_metrics)
    pd.DataFrame({"angle_deg": angle_centres, "smoothed_nm": mean_profile}).to_csv(
        args.out / "mean_profile.csv", index=False)

    # Type-A repeatability of the mean-profile descriptors: leave-one-out
    # jackknife across the kept revolutions. Each estimate leaves one
    # revolution out of the bin-averaged profile; the jackknife variance of
    # the N estimates measures how much any single revolution moves the
    # revolution-averaged descriptor values.
    sweep_ids = sorted(set(table["sweep_index"].astype(int).tolist()))
    if len(sweep_ids) >= 3 and mean_metrics:
        loo: dict[str, list] = {key: [] for key in mean_metrics}
        for leave in sweep_ids:
            subset = table[table["sweep_index"] != leave]
            _, mp_loo = P.binned_sweep_mean(subset, "smoothed_profile_nm", bin_deg=0.5)
            mp_loo = mp_loo - float(np.nanmean(mp_loo))
            loo_values = mean_profile_descriptors(mp_loo)
            for key in loo:
                loo[key].append(loo_values.get(key, np.nan))
        n_sweeps = len(sweep_ids)
        for key, values in loo.items():
            values = np.array([v for v in values if np.isfinite(v)], dtype=np.float64)
            if values.size < 3:
                continue
            mean_value = float(np.mean(values))
            jackknife_var = ((n_sweeps - 1) / n_sweeps) * float(np.sum((values - mean_value) ** 2))
            metrics[f"{key}_standard_uncertainty"] = float(np.sqrt(jackknife_var))
            metrics[f"{key}_expanded_uncertainty_95"] = float(student_t.ppf(0.975, n_sweeps - 1) * np.sqrt(jackknife_var))
    elif len(sweep_ids) == 2 and mean_metrics:
        # Two kept revolutions: no jackknife possible. Conservative Type-A
        # estimate of the mean-profile descriptor uncertainty from the
        # half-range of the two per-revolution descriptor values.
        per_rev: dict[str, list] = {key: [] for key in mean_metrics}
        for rev in sweep_ids:
            subset = table[table["sweep_index"] == rev]
            _, mp_rev = P.binned_sweep_mean(subset, "smoothed_profile_nm", bin_deg=0.5)
            mp_rev = mp_rev - float(np.nanmean(mp_rev))
            values = mean_profile_descriptors(mp_rev)
            for key in per_rev:
                per_rev[key].append(values.get(key, np.nan))
        for key, pair in per_rev.items():
            if len(pair) == 2 and all(np.isfinite(pair)):
                u = float(abs(pair[0] - pair[1]) / 2.0)
                metrics[f"{key}_standard_uncertainty"] = u
                metrics[f"{key}_expanded_uncertainty_95"] = u
    metadata = {
        "sample": args.label,
        "processed_frames": float(int(keep.sum())),
        "valid_phase_frames": float(int(keep.sum())),
        "dropped_sweeps": sorted(drop),
        "frames_per_sweep": float(FPS),
        "angle_step_deg": float(angle_step),
        "sample_model": "ceramic-roundness",
        "wavelength_nm": 532.0,
    }
    full = {**metadata, **metrics, **metrics_closure}
    with (args.out / "metrics.json").open("w", encoding="utf-8") as handle:
        json.dump(full, handle, indent=2)
    table.to_csv(args.out / "profile_analysis.csv", index=False)
    sweep_metrics.to_csv(args.out / "sweep_metric_uncertainty.csv", index=False)
    phase_subset = phase[keep].copy()
    phase_subset["angle_deg"] = angle_deg[keep]
    phase_subset["height_nm"] = height[keep]
    phase_subset["epsilon_unwrapped"] = epsilon_unwrapped[keep]
    phase_subset["sweep_angle_deg"] = sweep_angle[keep]
    phase_subset["continuous_angle_deg"] = frame_index[keep] * angle_step
    phase_subset["sweep_index"] = sweep_index[keep]
    if slip_frame_shift:
        frame_arr = phase_subset["frame_index"].to_numpy(dtype=int)
        sweep_arr = phase_subset["sweep_index"].to_numpy(dtype=int)
        ang_arr = phase_subset["angle_deg"].to_numpy(dtype=np.float64)
        for f, shift_deg in slip_frame_shift.items():
            mask = (sweep_arr == f // FPS) & (frame_arr >= f)
            ang_arr[mask] = (ang_arr[mask] + shift_deg) % 360.0
        phase_subset["angle_deg"] = ang_arr
    phase_subset.to_csv(args.out / "phase_sequence.csv", index=False)

    P.write_phase_processing_steps_pdf(args.out / "phase_processing_steps.pdf", args.label, "ceramic-roundness", phase_subset, table)
    P.write_profile_pdf(args.out / "profile_reconstruction.pdf", args.label, "ceramic-roundness", table, full)
    P.write_roundness_polar_pdf(args.out / "roundness_polar.pdf", args.label, table, full)

    print(f"{args.label} (dropped sweeps {sorted(drop)}): RONt {metrics['roundness_RONt_nm']:.0f} nm, "
          f"RONq {metrics['roundness_RONq_nm']:.0f} nm, Ra {metrics['profile_smoothed_Ra_nm']:.0f} nm, "
          f"Rq {metrics['profile_smoothed_Rq_nm']:.0f} nm, Rz {metrics['profile_smoothed_Rz_nm']:.0f} nm")
    print(f"outputs written to {args.out}")


if __name__ == "__main__":
    main()
