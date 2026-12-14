"""Remaining review analyses (Fujitsu execution copy, pandas/numpy only).

1. Empirical post-correction closure residual: per sweep, the 360-400 deg
   overlap sector re-measures the 0-40 deg sector; the binned difference
   of the detrended residual after the linear-ramp correction is the
   residual mismatch. RMS per sweep, summary per session.
2. Circular statistics of the best pairwise angular shifts per session
   (circular mean, resultant length R, circular sd).
3. Variance-component decomposition of mean-profile Ra (between-ball,
   between-session-within-ball, within-session) from the retained
   sessions.

Usage: python3 review_remaining.py --workers 8
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "data"
OUTDIR = HERE / "remaining"

SESSIONS = [
    ("A2", 1, "bearing_ball_1_waxed7_repeat_auto_h8_close"),
    ("A3", 1, "bearing_ball_1_waxed7_s3_auto_h8_close"),
    ("A4", 1, "bearing_ball_1_waxed7_s4_auto_h8_close"),
    ("A5", 1, "bearing_ball_1_waxed7_s5_auto_h8_close"),
    ("B1", 2, "bearing_ball_2_waxed7_auto_h8_close"),
    ("B2", 2, "bearing_ball_2_waxed7_s2_auto_h8_close"),
    ("B3", 2, "bearing_ball_2_waxed7_s3_auto_h8_close"),
    ("B4", 2, "bearing_ball_2_waxed7_s4_auto_h8_close"),
]


def overlap_residual(folder: Path) -> dict:
    t = pd.read_csv(folder / "profile_analysis.csv",
                    usecols=["angle_deg", "sweep_index", "detrended_residual_nm"])
    edges = np.arange(0.0, 40.5, 0.5)
    rms_per_sweep = []
    n_pairs = 0
    for sw, g in t.groupby("sweep_index"):
        a = g["angle_deg"].to_numpy(float)
        v = g["detrended_residual_nm"].to_numpy(float)
        rel = a - np.nanmin(a)                      # per-sweep relative angle
        first = (rel >= 0.0) & (rel < 40.0)
        last = (rel >= 360.0) & (rel <= 400.0)
        if first.sum() < 10 or last.sum() < 10:
            continue
        f1 = np.digitize(a[first], edges) - 1
        m1 = pd.Series(v[first]).groupby(f1).mean()
        f2 = np.digitize((a[last] - 360.0), edges) - 1
        m2 = pd.Series(v[last]).groupby(f2).mean()
        common = m1.index.intersection(m2.index)
        if len(common) < 5:
            continue
        diff = m1.loc[common].to_numpy() - m2.loc[common].to_numpy()
        rms_per_sweep.append(float(np.sqrt(np.mean(diff ** 2))))
        n_pairs += len(common)
    rms = np.array(rms_per_sweep) if rms_per_sweep else np.array([np.nan])
    return {"n_sweeps": int(rms.size), "n_bins": n_pairs,
            "rms_mean_nm": round(float(np.nanmean(rms)), 1),
            "rms_median_nm": round(float(np.nanmedian(rms)), 1),
            "rms_p90_nm": round(float(np.nanpercentile(rms, 90)), 1),
            "rms_max_nm": round(float(np.nanmax(rms)), 1)}


def circular_stats(shifts: list[float]) -> dict:
    a = np.deg2rad(shifts)
    C, S = np.cos(a).sum(), np.sin(a).sum()
    R = math.sqrt(C * C + S * S) / len(a)
    mean = float(np.rad2deg(np.arctan2(S, C)))
    sd = float(np.rad2deg(math.sqrt(-2 * math.log(max(R, 1e-12)))))
    return {"n": len(shifts), "R": round(R, 3),
            "circular_mean_deg": round(mean, 1),
            "circular_sd_deg": round(sd, 1)}


def session_job(args: tuple) -> dict:
    label, ball, folder_name = args
    folder = RES / folder_name
    ov = overlap_residual(folder)
    t = pd.read_csv(folder / "profile_analysis.csv",
                    usecols=["angle_deg", "sweep_index", "smoothed_profile_nm"])
    sweeps = sorted(t["sweep_index"].unique())
    edges = np.arange(0.0, 360.5, 0.5)
    profs = {}
    for sw in sweeps:
        g = t[t.sweep_index == sw]
        idx = np.digitize(g["angle_deg"], edges) - 1
        vals = g.groupby(idx)["smoothed_profile_nm"].mean()
        prof = np.full(len(edges) - 1, np.nan)
        prof[vals.index] = vals.values
        ok = np.isfinite(prof)
        prof = np.interp(np.arange(len(prof)), np.arange(len(prof))[ok],
                         prof[ok])
        profs[int(sw)] = prof - prof.mean()
    shifts = []
    for i, s1 in enumerate(sweeps):
        for s2 in sweeps[i + 1:]:
            a, b = profs[int(s1)], profs[int(s2)]
            A, B = np.fft.rfft(a), np.fft.rfft(b)
            corr = np.fft.irfft(A * np.conj(B), n=len(a))
            corr = np.roll(corr, len(a) // 2)
            shifts.append((int(np.argmax(corr)) - len(a) // 2) * 0.5)
    return {"session": label, "ball": ball,
            "overlap": ov, "circular": circular_stats(shifts)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    OUTDIR.mkdir(exist_ok=True)

    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        rows = pool.map(session_job, SESSIONS)

    res = {r["session"]: r for r in rows}
    lines = ["== REMAINING REVIEW ANALYSES =="]
    for r in rows:
        ov, cs = r["overlap"], r["circular"]
        lines.append(f"  {r['session']} (ball {r['ball']}): overlap residual "
                     f"mean {ov['rms_mean_nm']:.0f} nm, median "
                     f"{ov['rms_median_nm']:.0f} nm, p90 {ov['rms_p90_nm']:.0f} "
                     f"nm, max {ov['rms_max_nm']:.0f} nm "
                     f"({ov['n_sweeps']} sweeps); circular shift R={cs['R']}, "
                     f"mean {cs['circular_mean_deg']:.0f} deg, "
                     f"sd {cs['circular_sd_deg']:.0f} deg")
    # variance components of mean-profile Ra
    ra = {r["session"]: None for r in rows}
    for r in rows:
        t = pd.read_csv(RES / SESSIONS[[s[0] for s in SESSIONS].index(r["session"])][2] / "profile_analysis.csv",
                        usecols=["angle_deg", "sweep_index", "smoothed_profile_nm"])
        edges = np.arange(0.0, 360.5, 0.5)
        stack = []
        for sw, g in t.groupby("sweep_index"):
            idx = np.digitize(g["angle_deg"], edges) - 1
            vals = g.groupby(idx)["smoothed_profile_nm"].mean()
            prof = np.full(len(edges) - 1, np.nan)
            prof[vals.index] = vals.values
            ok = np.isfinite(prof)
            prof = np.interp(np.arange(len(prof)), np.arange(len(prof))[ok],
                             prof[ok])
            stack.append(prof - np.nanmean(prof))
        mean_prof = np.nanmean(np.vstack(stack), axis=0)
        ra[r["session"]] = float(np.nanmean(np.abs(mean_prof - np.nanmean(mean_prof))))
    b1 = [ra[s] for s, b, _ in SESSIONS if b == 1]
    b2 = [ra[s] for s, b, _ in SESSIONS if b == 2]
    sd_ball = float(np.std(b1 + b2, ddof=1))
    sd_within_ball = float(np.sqrt((np.var(b1, ddof=1) * 3 +
                                    np.var(b2, ddof=1) * 3) / 6))
    var_between_ball = max(sd_ball ** 2 - sd_within_ball ** 2, 0.0)
    res["variance_components_Ra"] = {
        "sd_total_nm": round(sd_ball, 1),
        "sd_within_ball_nm": round(sd_within_ball, 1),
        "var_between_ball_nm2": round(var_between_ball, 1),
        "note": "between-session sd includes genuine equator variation and "
                "re-mounting effects, which this design cannot separate"}
    lines.append("  mean-profile Ra variance components: total sd "
                 f"{sd_ball:.1f} nm, within-ball sd {sd_within_ball:.1f} nm, "
                 f"between-ball var {var_between_ball:.0f} nm^2 "
                 f"(equator/remount confounded)")
    (OUTDIR / "remaining.json").write_text(json.dumps(res, indent=2))
    (OUTDIR / "remaining.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
