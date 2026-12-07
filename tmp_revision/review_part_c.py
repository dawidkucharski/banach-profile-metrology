"""Review analysis part C: sensitivity across ALL 8 sessions.

- harmonic order sweep (1, 2, 4, 6, 8, 10)
- slip threshold sweep (30, 45, 60, 75, 90) from per-session jump validation
- closure on/off
- GENUINE final-filter smoothing sweep: the production filter is
  UnivariateSpline(s = 0.01 * N * var) applied to the post-harmonic residual;
  the `degrees_of_freedom` argument of robust_spline_smooth does NOT reach the
  smoothing computation (verified in the source). Here the multiplicative
  factor c in s = c * 0.01 * N * var is varied (0.001, 0.01, 0.1, 1.0).
- revolution pairwise RMS differences and retention statistics.

One worker per session (8 processes, spawn context).
Outputs: tmp_revision/review_part_c.txt (text report) and
tmp_revision/review_part_c.json (machine-readable).
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import UnivariateSpline

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402
import recompute_bearing_ball_subset as R  # noqa: E402

RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = PROJECT / "tmp_revision"

SESSION_DIRS = {
    "A2": "bearing_ball_1_waxed7_repeat_auto_h8_close",
    "A3": "bearing_ball_1_waxed7_s3_auto_h8_close",
    "A4": "bearing_ball_1_waxed7_s4_auto_h8_close",
    "A5": "bearing_ball_1_waxed7_s5_auto_h8_close",
    "B1": "bearing_ball_2_waxed7_auto_h8_close",
    "B2": "bearing_ball_2_waxed7_s2_auto_h8_close",
    "B3": "bearing_ball_2_waxed7_s3_auto_h8_close",
    "B4": "bearing_ball_2_waxed7_s4_auto_h8_close",
}

RAW_DIRS = {
    "A2": "bearing_ball_1_waxed7_repeat",
    "A3": "bearing_ball_1_waxed7_s3",
    "A4": "bearing_ball_1_waxed7_s4",
    "A5": "bearing_ball_1_waxed7_s5",
    "B1": "bearing_ball_2_waxed7",
    "B2": "bearing_ball_2_waxed7_s2",
    "B3": "bearing_ball_2_waxed7_s3",
    "B4": "bearing_ball_2_waxed7_s4",
}

VALIDATION_DIRS = {
    "A2": "bearing_balls_jump_validation_waxed1_repeat",
    "A3": "bearing_balls_jump_validation_waxed1_s3",
    "A4": "bearing_balls_jump_validation_waxed1_s4",
    "A5": "bearing_balls_jump_validation_waxed1_s5",
    "B1": "bearing_balls_jump_validation_waxed2",
    "B2": "bearing_balls_jump_validation_waxed2_s2",
    "B3": "bearing_balls_jump_validation_waxed2_s3",
    "B4": "bearing_balls_jump_validation_waxed2_s4",
}


def descriptors(residual: np.ndarray, smoothed: np.ndarray,
                angle: np.ndarray, sweep: np.ndarray) -> dict:
    frame = pd.DataFrame({"angle_deg": angle, "sweep_index": sweep,
                          "smoothed_profile_nm": smoothed})
    _, mean = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
    mean = mean - np.nanmean(mean)
    return {
        "pooled_RONt": float(np.nanmax(residual) - np.nanmin(residual)),
        "pooled_Ra": float(np.nanmean(np.abs(smoothed))),
        "mean_RONt": float(np.nanmax(mean) - np.nanmin(mean)),
        "mean_RONq": float(np.sqrt(np.nanmean(mean ** 2))),
        "mean_Ra": float(np.nanmean(np.abs(mean))),
    }


def chain_once(folder: Path, height0: np.ndarray, geometry, drops: set,
               harmonics: int, close: bool, sm_factor: float | None) -> dict:
    """One full processing chain on fresh copies. sm_factor varies the final
    smoothing s = sm_factor * 0.01 * N * var (None = production 0.01)."""
    sweep_index, sweep_angle, angle_deg, useful = geometry[1:]
    keep = np.array([int(s) not in drops for s in sweep_index], dtype=bool)
    height = height0.copy()
    if close:
        R.apply_overlap_closure(height, sweep_index, sweep_angle, angle_deg)
    table, _ = P.fit_ceramic_profile(
        height_nm=height[keep], angle_deg=angle_deg[keep],
        sweep_index=sweep_index[keep].astype(int), useful_mask=useful[keep],
        spline_degrees_of_freedom=20)
    if harmonics >= 2:
        residual = table["detrended_residual_nm"].to_numpy(np.float64)
        cleaned = R.remove_harmonics(residual, table["angle_deg"].to_numpy(np.float64),
                                     table["sweep_index"].to_numpy(int), harmonics)
        table["detrended_residual_nm"] = cleaned
    residual = table["detrended_residual_nm"].to_numpy(np.float64)
    valid = np.isfinite(residual)
    if sm_factor is None:
        smoothed = P.robust_spline_smooth(residual, degrees_of_freedom=20)
    else:
        x = np.arange(residual.size, dtype=np.float64)
        s = max(1e-9, sm_factor * 0.01 * valid.sum() * float(np.nanvar(residual[valid])))
        smoothed = UnivariateSpline(x[valid], residual[valid], s=s, k=3)(x)
    smoothed -= np.nanmean(smoothed)
    return descriptors(residual, smoothed, table["angle_deg"], table["sweep_index"])


def run_session(label: str) -> dict:
    R.set_fps(20000)
    folder = RES / RAW_DIRS[label]
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    geometry = R.build_geometry_from_log(
        phase["frame_index"].to_numpy(int), str(folder / "position_log.txt"))
    height0 = phase["height_nm"].to_numpy(np.float64)
    out: dict = {"label": label}

    # production drop set from balls_summary.csv
    summary = pd.read_csv(RES / "balls_summary.csv")
    row = summary[(summary.ball == (1 if label.startswith("A") else 2))
                  & (summary.session == (RAW_DIRS[label].split("waxed7")[-1].lstrip("_") or "s1"))
                  & summary.variant.str.endswith("auto_h8_close")].iloc[0]
    drops = {int(s) for s in str(row["dropped_sweeps"]).split(",")}

    out["harmonics"] = {}
    for h in (1, 2, 4, 6, 8, 10):
        out["harmonics"][h] = chain_once(folder, height0, geometry, drops, h, True, None)

    # threshold sweep from the per-session jump validation
    val = pd.read_csv(PROJECT / "results" / VALIDATION_DIRS[label] / "jump_validation.csv")
    real = val[val["verdict"] == "REAL"]
    counts = real.groupby(real["frame"] // 20000).size().to_dict()
    out["threshold_counts"] = {int(k): int(v) for k, v in counts.items()}
    out["thresholds"] = {}
    for thr in (30, 45, 60, 75, 90):
        d = {0} | {int(s) for s, c in counts.items() if c > thr}
        out["thresholds"][thr] = {"drops": sorted(d),
                                  "res": chain_once(folder, height0, geometry, d, 8, True, None)}

    out["closure"] = {
        "on": chain_once(folder, height0, geometry, drops, 8, True, None),
        "off": chain_once(folder, height0, geometry, drops, 8, False, None),
    }

    # genuine final-filter smoothing sweep (production factor c = 0.01)
    out["smoothing"] = {}
    for c in (0.001, 0.01, 0.1, 1.0):
        out["smoothing"][c] = chain_once(folder, height0, geometry, drops, 8, True, c)

    # revolution pairwise RMS differences on the shipped (production) analysis
    table = pd.read_csv(RES / SESSION_DIRS[label] / "profile_analysis.csv")
    sweeps = sorted(table["sweep_index"].unique())
    profiles = {}
    for s in sweeps:
        g = table[table.sweep_index == s]
        angle, prof = P.bin_sweep_by_angle(g["angle_deg"], g["smoothed_profile_nm"], 0.5)
        profiles[int(s)] = (angle, prof - np.nanmean(prof))
    rms_diffs = []
    for i, s1 in enumerate(sweeps):
        for s2 in sweeps[i + 1:]:
            a1, v1 = profiles[int(s1)]
            _, v2 = profiles[int(s2)]
            m = np.isfinite(v1) & np.isfinite(v2)
            if m.sum() > 100:
                rms_diffs.append(float(np.sqrt(np.nanmean((v1[m] - v2[m]) ** 2))))
    stack = np.vstack([v for _, v in profiles.values()])
    pointwise_sd = float(np.sqrt(np.nanmean(np.nanvar(stack, axis=0))))
    out["rev_rms_pairwise_nm"] = sorted(round(r, 1) for r in rms_diffs)
    out["rev_pointwise_sd_nm"] = round(pointwise_sd, 1)
    out["kept_revs"] = int(row["kept_sweeps"])
    return out


def main() -> None:
    labels = list(SESSION_DIRS)
    results = {}
    with ProcessPoolExecutor(max_workers=8, mp_context=__import__("multiprocessing").get_context("spawn")) as pool:
        for label, res in zip(labels, pool.map(run_session, labels)):
            results[label] = res
            print(f"{label}: harmonics done, thr counts {res['threshold_counts']}",
                  flush=True)

    lines = []
    for label in labels:
        r = results[label]
        lines.append(f"== {label} (kept revs {r['kept_revs']}, production drops) ==")
        for h, d in r["harmonics"].items():
            lines.append(f"  h={h:2d}: mean_RONt={d['mean_RONt']:7.1f} "
                         f"mean_RONq={d['mean_RONq']:6.1f} mean_Ra={d['mean_Ra']:6.1f} "
                         f"| pooled_RONt={d['pooled_RONt']:7.1f}")
        lines.append(f"  REAL counts/sweep: {r['threshold_counts']}")
        for thr, t in r["thresholds"].items():
            d = t["res"]
            lines.append(f"  thr={thr:2d} drops={t['drops']}: mean_RONt={d['mean_RONt']:7.1f} "
                         f"mean_RONq={d['mean_RONq']:6.1f} mean_Ra={d['mean_Ra']:6.1f}")
        d = r["closure"]["on"]
        e = r["closure"]["off"]
        lines.append(f"  closure on : mean_RONt={d['mean_RONt']:7.1f} mean_Ra={d['mean_Ra']:6.1f} "
                     f"pooled_RONt={d['pooled_RONt']:7.1f}")
        lines.append(f"  closure off: mean_RONt={e['mean_RONt']:7.1f} mean_Ra={e['mean_Ra']:6.1f} "
                     f"pooled_RONt={e['pooled_RONt']:7.1f}")
        for c, d in r["smoothing"].items():
            lines.append(f"  sm_factor={c:5.3f}: mean_RONt={d['mean_RONt']:7.1f} "
                         f"mean_RONq={d['mean_RONq']:6.1f} mean_Ra={d['mean_Ra']:6.1f}")
        lines.append(f"  revolution pairwise RMS diffs (nm): {r['rev_rms_pairwise_nm']}; "
                     f"pointwise SD (0.5-deg bins): {r['rev_pointwise_sd_nm']} nm")
        lines.append("")

    report = "\n".join(lines)
    print(report)
    (OUT / "review_part_c.txt").write_text(report + "\n")
    with (OUT / "review_part_c.json").open("w") as handle:
        json.dump(results, handle, indent=2)
    print("wrote review_part_c.txt / review_part_c.json")


if __name__ == "__main__":
    main()
