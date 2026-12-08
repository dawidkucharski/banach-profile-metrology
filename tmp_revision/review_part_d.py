"""Review part D: B3 investigation + discrimination-capability sensitivity.

A. B3: per-revolution profiles/descriptors, jackknife, cancellation,
   registration (optimal-lag cross-correlation), event counts.
B. Discrimination sensitivity: per processing configuration compute
   ball means, per-ball SDs, diff, pooled sigma_sess, 95% CI, exact D80.
   Configurations: baseline, thresholds 30/90, harmonics 4/10, closure off,
   stronger smoothing (x10). Sources: review_part_c.json, smoothing_strong.json.
C. Angular-offset-only Monte Carlo for A4 (invariance check).
D. Relative variability (CV) of descriptors at baseline.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402

RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = PROJECT / "tmp_revision"

B3 = RES / "bearing_ball_2_waxed7_s3_auto_h8_close"
LABELS = ["A2", "A3", "A4", "A5", "B1", "B2", "B3", "B4"]
BALLS = [1, 1, 1, 1, 2, 2, 2, 2]


def d80_exact(sigma: float, n: int, power: float = 0.8) -> float:
    nu = 2 * n - 2
    tcrit = stats.t.ppf(0.975, nu)
    ncp = brentq(lambda nc: stats.nct.cdf(-tcrit, nu, nc)
                 + (1 - stats.nct.cdf(tcrit, nu, nc)) - power, 0.1, 100.0)
    return ncp * sigma * np.sqrt(2.0 / n)


def summary(config: dict) -> dict:
    vals = {l: config[l] for l in LABELS}
    g1 = np.array([vals[l] for l, b in zip(LABELS, BALLS) if b == 1])
    g2 = np.array([vals[l] for l, b in zip(LABELS, BALLS) if b == 2])
    pooled = np.sqrt((3 * np.var(g1, ddof=1) + 3 * np.var(g2, ddof=1)) / 6)
    diff = g1.mean() - g2.mean()
    nu = 6
    ci = stats.t.interval(0.95, nu, loc=diff, scale=pooled * np.sqrt(2 / 4))
    return {"ball1": g1, "ball2": g2, "diff": diff, "sd1": np.std(g1, ddof=1),
            "sd2": np.std(g2, ddof=1), "pooled": pooled, "ci": ci,
            "d80_4": d80_exact(pooled, 4), "d80_5": d80_exact(pooled, 5)}


def main() -> None:
    lines: list[str] = []
    part_c = json.load(open(OUT / "review_part_c.json"))
    strong = json.load(open(OUT / "smoothing_strong.json"))

    # ---- A. B3 investigation ----
    lines.append("== B3 INVESTIGATION ==")
    table = pd.read_csv(B3 / "profile_analysis.csv")
    sweeps = sorted(table["sweep_index"].unique())
    per_rev = {}
    for s in sweeps:
        g = table[table.sweep_index == s]
        angle, prof = P.bin_sweep_by_angle(g["angle_deg"], g["smoothed_profile_nm"], 0.5)
        prof = prof - np.nanmean(prof)
        per_rev[s] = (angle, prof)
        lines.append(f"  rev {int(s)}: Ra={np.nanmean(np.abs(prof)):6.1f} "
                     f"RONt={np.nanmax(prof)-np.nanmin(prof):6.1f} "
                     f"RONq={np.sqrt(np.nanmean(prof**2)):6.1f}")
    # mean-profile descriptors vs mean of per-rev descriptors (cancellation)
    stack = np.vstack([v for _, v in per_rev.values()])
    mean_prof = np.nanmean(stack, axis=0)
    desc_mean = {"Ra": np.nanmean(np.abs(mean_prof)),
                 "RONt": np.nanmax(mean_prof) - np.nanmin(mean_prof),
                 "RONq": np.sqrt(np.nanmean(mean_prof ** 2))}
    per_rev_desc = {"Ra": [np.nanmean(np.abs(v)) for _, v in per_rev.values()],
                    "RONq": [np.sqrt(np.nanmean(v ** 2)) for _, v in per_rev.values()],
                    "RONt": [np.nanmax(v) - np.nanmin(v) for _, v in per_rev.values()]}
    lines.append(f"  descriptor(mean profile): Ra={desc_mean['Ra']:.1f} "
                 f"RONq={desc_mean['RONq']:.1f} RONt={desc_mean['RONt']:.1f}")
    lines.append(f"  mean(per-rev descriptors): Ra={np.mean(per_rev_desc['Ra']):.1f} "
                 f"RONq={np.mean(per_rev_desc['RONq']):.1f} RONt={np.mean(per_rev_desc['RONt']):.1f}")
    lines.append(f"  cancellation ratio (desc(mean)/mean(desc)): "
                 f"Ra={desc_mean['Ra']/np.mean(per_rev_desc['Ra']):.2f}, "
                 f"RONq={desc_mean['RONq']/np.mean(per_rev_desc['RONq']):.2f}, "
                 f"RONt={desc_mean['RONt']/np.mean(per_rev_desc['RONt']):.2f}")
    # jackknife replication
    loo = []
    for leave in sweeps:
        keep = [s for s in sweeps if s != leave]
        sub = table[table.sweep_index.isin(keep)]
        _, mp = P.binned_sweep_mean(sub, "smoothed_profile_nm", bin_deg=0.5)
        mp = mp - np.nanmean(mp)
        loo.append(np.nanmean(np.abs(mp)))
    loo = np.array(loo)
    lines.append(f"  LOO jackknife mean-Ra estimates: {np.round(loo, 1)}")
    lines.append(f"  jackknife u_A = {np.sqrt(4/5*np.sum((loo-loo.mean())**2)):.2f} nm")
    # registration: optimal-lag correlation between rev pairs
    for i, s1 in enumerate(sweeps):
        for s2 in sweeps[i + 1:]:
            v1 = per_rev[s1][1]
            v2 = per_rev[s2][1]
            m = np.isfinite(v1) & np.isfinite(v2)
            a, b = v1[m], v2[m]
            best = max((-lag, np.corrcoef(a, np.roll(b, lag))[0, 1]) for lag in range(-6, 7))
            lines.append(f"  rev {int(s1)} vs {int(s2)}: optimal lag={best[0]} bins "
                         f"(r={best[1]:.3f}, lag0 r={np.corrcoef(a,b)[0,1]:.3f})")
    val = pd.read_csv(PROJECT / "results" / "bearing_balls_jump_validation_waxed2_s3" / "jump_validation.csv")
    real = val[val["verdict"] == "REAL"]
    lines.append(f"  B3 REAL event counts per sweep: {real.groupby(real['frame']//20000).size().to_dict()}")

    # ---- B. discrimination sensitivity ----
    lines.append("\n== DISCRIMINATION-CAPABILITY SENSITIVITY (mean Ra, nm) ==")
    configs = {"baseline": {l: part_c[l]["harmonics"]["8"]["mean_Ra"] for l in LABELS}}
    for thr in (30, 90):
        configs[f"threshold {thr}"] = {l: part_c[l]["thresholds"][str(thr)]["res"]["mean_Ra"] for l in LABELS}
    for h in (4, 10):
        configs[f"harmonics {h}"] = {l: part_c[l]["harmonics"][str(h)]["mean_Ra"] for l in LABELS}
    configs["closure off"] = {l: part_c[l]["closure"]["off"]["mean_Ra"] for l in LABELS}
    configs["smooth x10"] = {l: strong[l][1]["mean_Ra"] for l in LABELS}
    out = {}
    for name, cfg in configs.items():
        s = summary(cfg)
        out[name] = {k: (float(v) if np.isscalar(v) else [float(x) for x in v])
                     for k, v in s.items() if k != "ball1" and k != "ball2"}
        out[name]["ball1_mean"] = float(s["ball1"].mean())
        out[name]["ball2_mean"] = float(s["ball2"].mean())
        lines.append(f"  {name:14s}: dRa={s['diff']:6.1f} | sd1={s['sd1']:5.1f} "
                     f"sd2={s['sd2']:5.1f} pooled={s['pooled']:5.1f} | "
                     f"CI=({s['ci'][0]:5.1f},{s['ci'][1]:5.1f}) | "
                     f"D80 n4={s['d80_4']:5.1f} n5={s['d80_5']:5.1f}")

    # ---- C. angular-offset-only MC (A4) ----
    lines.append("\n== A4 ANGULAR-OFFSET-ONLY MC (2000 trials) ==")
    folder = RES / "bearing_ball_1_waxed7_s4_auto_h8_close"
    t = pd.read_csv(folder / "profile_analysis.csv")
    res = t["detrended_residual_nm"].to_numpy(np.float64)
    sm = t["smoothed_profile_nm"].to_numpy(np.float64)
    angle = t["angle_deg"].to_numpy(np.float64)
    sweep = t["sweep_index"].to_numpy(np.int64)
    rng = np.random.default_rng(20261208)
    vals = []
    import compute_descriptor_uncertainty as C  # noqa: E402
    for _ in range(2000):
        pert = (angle + float(rng.normal(0.0, 0.0003))) % 360.0
        vals.append(C.descriptors_of(res, sm, pert, sweep)["mean_profile_Ra_nm"])
    vals = np.array(vals)
    lines.append(f"  u_B(mean Ra) from global offset 0.0003 deg alone: {np.std(vals):.3f} nm")

    # ---- D. relative variability ----
    lines.append("\n== RELATIVE BETWEEN-SESSION VARIABILITY (baseline) ==")
    summary_csv = pd.read_csv(RES / "balls_summary.csv")
    sub = summary_csv[summary_csv.variant.str.endswith("auto_h8_close")]
    for key, name in [("mean_profile_Ra_nm", "Ra"), ("mean_profile_roundness_RONq_nm", "RONq"),
                      ("mean_profile_roundness_RONt_nm", "RONt"),
                      ("mean_profile_banach_linf_nm", "Linf")]:
        v = sub[key].to_numpy(float)
        pooled = np.sqrt((3 * np.var(v[:4], ddof=1) + 3 * np.var(v[4:], ddof=1)) / 6)
        grand = np.abs(v.mean())
        lines.append(f"  {name:5s}: sigma_sess={pooled:6.1f} nm, |grand mean|={grand:6.1f} nm, "
                     f"CV={100*pooled/grand:5.1f}%")

    report = "\n".join(lines)
    print(report)
    (OUT / "review_part_d.txt").write_text(report + "\n")
    with (OUT / "review_part_d.json").open("w") as handle:
        json.dump(out, handle, indent=2)


if __name__ == "__main__":
    main()
