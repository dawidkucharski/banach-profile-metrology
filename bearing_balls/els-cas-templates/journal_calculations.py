"""Journal-paper calculations from the existing TG interferometer data.

1. Experimental transfer function of the complete processing chain:
   synthetic circular harmonics of orders 2..26 injected at 100 nm through
   the full A4 pipeline; per-order gain computed as
   gain_k = 2 * delta(RONq^2) / A^2 for the revolution-averaged profile.
2. Session-level revolution coherence (registration diagnostics) for all
   eight retained sessions: pairwise Pearson r and best circular shift.
3. Closure-drift statistics from sweep_closure.csv across sessions.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402
import recompute_bearing_ball_subset as R  # noqa: E402

RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = Path(__file__).resolve().parent

A4_RAW = RES / "bearing_ball_1_waxed7_s4"
A4_DROPS = {0, 5, 6}
AMP = 100.0


def full_chain(folder: Path, drops: set, harmonics: int = 8, dof: int = 20,
               close: bool = True, inject: tuple = (0.0, 12)) -> dict:
    phase = pd.read_csv(folder / "phase_sequence.csv",
                        usecols=["frame_index", "height_nm"])
    R.set_fps(20000)
    _, sweep_index, sweep_angle, angle_deg, useful = R.build_geometry_from_log(
        phase["frame_index"].to_numpy(int), str(folder / "position_log.txt"))
    keep = np.array([int(s) not in drops for s in sweep_index], dtype=bool)
    height = phase["height_nm"].to_numpy(np.float64).copy()
    amp, order = inject
    if amp:
        height += amp * np.sin(order * np.deg2rad(angle_deg))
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


def transfer_function() -> None:
    lines = ["== CHAIN TRANSFER FUNCTION (A4, 100 nm injection, mean profile) =="]
    base = full_chain(A4_RAW, A4_DROPS, inject=(0.0, 12))
    table = []
    for k in range(2, 27):
        d = full_chain(A4_RAW, A4_DROPS, inject=(AMP, k))
        dq2 = d["mean_RONq"] ** 2 - base["mean_RONq"] ** 2
        gain = 2.0 * dq2 / AMP ** 2
        d_ra = d["mean_Ra"] - base["mean_Ra"]
        d_ronq = d["mean_RONq"] - base["mean_RONq"]
        d_pq = d["pooled_RONq"] - base["pooled_RONq"]
        table.append({"order": k, "gain_RONq": round(gain, 4),
                      "d_mean_Ra_nm": round(d_ra, 2),
                      "d_mean_RONq_nm": round(d_ronq, 2),
                      "d_pooled_RONq_nm": round(d_pq, 2)})
        lines.append(f"  k={k:2d}: gain_RONq={gain:+.4f} | dRa={d_ra:+6.2f} "
                     f"| dRONq={d_ronq:+6.2f} | dPooledRONq={d_pq:+6.2f}")
    (OUT / "transfer_function.json").write_text(json.dumps(
        {"base": base, "amplitude_nm": AMP, "orders": table}, indent=2))
    (OUT / "transfer_function.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def session_coherence() -> None:
    lines = ["== SESSION-LEVEL REVOLUTION COHERENCE (0.5 deg bins, smoothed) =="]
    summary = []
    for label, ball, folder_name in [
        ("A2", 1, "bearing_ball_1_waxed7_repeat_auto_h8_close"),
        ("A3", 1, "bearing_ball_1_waxed7_s3_auto_h8_close"),
        ("A4", 1, "bearing_ball_1_waxed7_s4_auto_h8_close"),
        ("A5", 1, "bearing_ball_1_waxed7_s5_auto_h8_close"),
        ("B1", 2, "bearing_ball_2_waxed7_auto_h8_close"),
        ("B2", 2, "bearing_ball_2_waxed7_s2_auto_h8_close"),
        ("B3", 2, "bearing_ball_2_waxed7_s3_auto_h8_close"),
        ("B4", 2, "bearing_ball_2_waxed7_s4_auto_h8_close"),
    ]:
        folder = RES / folder_name
        if not folder.exists():
            continue
        table = pd.read_csv(folder / "profile_analysis.csv")
        sweeps = sorted(table["sweep_index"].unique())
        profs = {}
        edges = np.arange(0.0, 360.5, 0.5)
        for s in sweeps:
            g = table[table.sweep_index == s]
            idx = np.digitize(g["angle_deg"], edges) - 1
            vals = g.groupby(idx)["smoothed_profile_nm"].mean()
            prof = np.full(len(edges) - 1, np.nan)
            prof[vals.index] = vals.values
            ok = np.isfinite(prof)
            prof = np.interp(np.arange(len(prof)), np.arange(len(prof))[ok], prof[ok])
            profs[int(s)] = prof - prof.mean()
        rs, shifts = [], []
        for i, s1 in enumerate(sweeps):
            for s2 in sweeps[i + 1:]:
                a, b = profs[int(s1)], profs[int(s2)]
                rs.append(float(np.corrcoef(a, b)[0, 1]))
                A, B = np.fft.rfft(a), np.fft.rfft(b)
                corr = np.fft.irfft(A * np.conj(B), n=len(a))
                corr = np.roll(corr, len(a) // 2)
                shifts.append((int(np.argmax(corr)) - len(a) // 2) * 0.5)
        rs = np.array(rs)
        summary.append({"session": label, "n_revs": len(sweeps),
                        "mean_r": float(rs.mean()), "min_r": float(rs.min()),
                        "max_abs_r": float(np.abs(rs).max()),
                        "best_shift_deg": float(np.median(shifts))})
        lines.append(f"  {label} (ball {ball}, {len(sweeps)} revs): "
                     f"mean r={rs.mean():+.3f} min r={rs.min():+.3f} "
                     f"max|r|={np.abs(rs).max():.3f} | median best shift "
                     f"={np.median(shifts):+.1f} deg")
    (OUT / "session_coherence.json").write_text(json.dumps(summary, indent=2))
    (OUT / "session_coherence.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def closure_stats() -> None:
    lines = ["== CLOSURE-DRIFT STATISTICS (sweep_closure.csv per session) =="]
    rows = []
    for folder in sorted(RES.glob("*_auto_h8_close")):
        f = folder / "sweep_closure.csv"
        if not f.exists():
            continue
        df = pd.read_csv(f)
        col = None
        for c in df.columns:
            if "drift" in c.lower() or "delta" in c.lower():
                col = c
                break
        if col is None:
            continue
        v = df[col].to_numpy(float)
        rows.append({"session": folder.name, "n": int(v.size),
                     "mean": float(np.mean(np.abs(v))), "sd": float(np.std(v)),
                     "iqr": float(np.percentile(v, 75) - np.percentile(v, 25)),
                     "max_abs": float(np.max(np.abs(v)))})
        lines.append(f"  {folder.name}: n={v.size} mean|d|={np.mean(np.abs(v)):.1f} "
                     f"sd={np.std(v):.1f} IQR={np.percentile(v,75)-np.percentile(v,25):.1f} "
                     f"max|d|={np.max(np.abs(v)):.1f}")
    (OUT / "closure_drift_stats.json").write_text(json.dumps(rows, indent=2))
    (OUT / "closure_drift_stats.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    transfer_function()
    print()
    session_coherence()
    print()
    closure_stats()
