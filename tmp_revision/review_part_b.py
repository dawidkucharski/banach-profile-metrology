"""Review analysis part B: statistics, spline-dof, harmonics, thresholds,
closure, injection, revolution correlations. All in-process on A4 + summary.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "scripts"))
import reconstruct_radial_profile_sequence as P  # noqa: E402
import recompute_bearing_ball_subset as R  # noqa: E402

RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = PROJECT / "tmp_revision"
OUT.mkdir(exist_ok=True)


def full_chain(folder: Path, drops: set, harmonics: int = 8, dof: int = 20,
               close: bool = True, inject: tuple = (0.0, 12)) -> dict:
    """Exact replica of the recompute chain: geometry -> drop -> closure ->
    LSC -> spline(dof) -> harmonics(2..N) -> re-spline(dof) -> descriptors."""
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
    frame = pd.DataFrame({"angle_deg": table["angle_deg"], "sweep_index": table["sweep_index"],
                          "smoothed_profile_nm": smoothed})
    _, mean = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
    mean = mean - np.nanmean(mean)
    return {
        "pooled_RONt": float(np.nanmax(residual) - np.nanmin(residual)),
        "pooled_RONq": float(np.sqrt(np.nanmean(residual**2))),
        "pooled_Ra": float(np.nanmean(np.abs(smoothed))),
        "mean_RONt": float(np.nanmax(mean) - np.nanmin(mean)),
        "mean_RONq": float(np.sqrt(np.nanmean(mean**2))),
        "mean_Ra": float(np.nanmean(np.abs(mean))),
    }


def main() -> None:
    lines: list[str] = []
    a4 = RES / "bearing_ball_1_waxed7_s4"
    drops_a4 = {0, 5, 6}

    df = pd.read_csv(RES / "balls_summary.csv")
    sub = df[df.variant.str.endswith("auto_h8_close")].copy()
    b1 = sub[sub.ball == 1]["mean_profile_Ra_nm"].to_numpy(float)
    b2 = sub[sub.ball == 2]["mean_profile_Ra_nm"].to_numpy(float)
    n1, n2 = len(b1), len(b2)
    pooled = np.sqrt(((n1 - 1) * np.var(b1, ddof=1) + (n2 - 1) * np.var(b2, ddof=1)) / (n1 + n2 - 2))
    diff = b1.mean() - b2.mean()
    se = pooled * np.sqrt(1 / n1 + 1 / n2)
    nu = n1 + n2 - 2
    t = diff / se
    p_t = 2 * (1 - stats.t.cdf(abs(t), nu))
    ci = stats.t.interval(0.95, nu, loc=diff, scale=se)
    w_num = (np.var(b1, ddof=1) / n1 + np.var(b2, ddof=1) / n2) ** 2
    w_den = (np.var(b1, ddof=1) / n1) ** 2 / (n1 - 1) + (np.var(b2, ddof=1) / n2) ** 2 / (n2 - 1)
    p_welch = 2 * (1 - stats.t.cdf(abs(diff) / np.sqrt(np.var(b1, ddof=1) / n1 + np.var(b2, ddof=1) / n2), w_num / w_den))
    allv = np.concatenate([b1, b2])
    count = sum(1 for idx in itertools.combinations(range(8), 4)
                if allv[list(idx)].mean() - allv[[i for i in range(8) if i not in idx]].mean() >= abs(diff))
    p_perm = 2 * count / 70
    nu_m = 2 * 4 - 2
    tcrit = stats.t.ppf(0.975, nu_m)
    ncp80 = brentq(lambda nc: stats.nct.cdf(-tcrit, nu_m, nc) + (1 - stats.nct.cdf(tcrit, nu_m, nc)) - 0.8, 0.1, 20)
    mdd_exact = ncp80 * pooled * np.sqrt(2 / 4)
    mdd_approx = (stats.t.ppf(0.975, nu_m) + stats.t.ppf(0.8, nu_m)) * pooled * np.sqrt(2 / 4)
    chi_lo, chi_hi = stats.chi2.ppf([0.025, 0.975], nu)
    sig_lo, sig_hi = np.sqrt(pooled**2 * nu / chi_hi), np.sqrt(pooled**2 * nu / chi_lo)

    lines += ["== STATISTICS (mean Ra, 8 sessions, A1 excluded) ==",
              f"ball1 n={n1} mean={b1.mean():.2f} sd={b1.std(ddof=1):.2f} | {np.round(b1,1)}",
              f"ball2 n={n2} mean={b2.mean():.2f} sd={b2.std(ddof=1):.2f} | {np.round(b2,1)}",
              f"pooled sigma_sess={pooled:.2f} | diff={diff:.2f} | se={se:.2f}",
              f"95% CI diff: ({ci[0]:.2f}, {ci[1]:.2f})",
              f"Student t={t:.3f} p={p_t:.4f} | Welch p={p_welch:.4f} | permutation p={p_perm:.4f}",
              f"MDD exact nct={mdd_exact:.2f} | approx={mdd_approx:.2f} nm",
              f"sigma_sess 95% CI: ({sig_lo:.2f}, {sig_hi:.2f}) nm"]

    lines += ["", "== HARMONIC ORDER (A4, drops 0,5,6, dof 20, closure) =="]
    for h in (1, 2, 4, 6, 8, 10):
        d = full_chain(a4, drops_a4, harmonics=h)
        lines.append(f"h={h:2d}: mean_RONt={d['mean_RONt']:7.1f} mean_RONq={d['mean_RONq']:6.1f} "
                     f"mean_Ra={d['mean_Ra']:6.1f} | pooled_RONt={d['pooled_RONt']:7.1f}")

    val = pd.read_csv(PROJECT / "results" / "bearing_balls_jump_validation_waxed1_s4" / "jump_validation.csv")
    real = val[val["verdict"] == "REAL"]
    counts = real.groupby(real["frame"] // 20000).size().to_dict()
    lines += ["", f"== SLIP THRESHOLD (A4, per-sweep REAL counts {counts}) =="]
    for thr in (30, 45, 60, 75, 90):
        drops = {0} | {int(s) for s, c in counts.items() if c > thr}
        d = full_chain(a4, drops, harmonics=8)
        lines.append(f"thr={thr:2d} drops={sorted(drops)}: mean_RONt={d['mean_RONt']:7.1f} "
                     f"mean_RONq={d['mean_RONq']:6.1f} mean_Ra={d['mean_Ra']:6.1f}")

    lines += ["", "== SPLINE DOF (A4, h8, drops 0,5,6) =="]
    for dof in (10, 20, 40, 80):
        d = full_chain(a4, drops_a4, harmonics=8, dof=dof)
        lines.append(f"dof={dof:3d}: mean_RONt={d['mean_RONt']:7.1f} mean_RONq={d['mean_RONq']:6.1f} "
                     f"mean_Ra={d['mean_Ra']:6.1f} | pooled_RONt={d['pooled_RONt']:7.1f}")

    lines += ["", "== CLOSURE ON/OFF (A4, h8, dof 20) =="]
    for cl in (True, False):
        d = full_chain(a4, drops_a4, harmonics=8, close=cl)
        lines.append(f"close={cl}: mean_RONt={d['mean_RONt']:7.1f} mean_RONq={d['mean_RONq']:6.1f} "
                     f"mean_Ra={d['mean_Ra']:6.1f} | pooled_RONt={d['pooled_RONt']:7.1f}")

    lines += ["", "== INJECTION (A4, h8): 100 nm sinusoids =="]
    base = full_chain(a4, drops_a4, harmonics=8)
    for order in (6, 12):
        inj = full_chain(a4, drops_a4, harmonics=8, inject=(100.0, order))
        lines.append(f"order={order:2d}: pooled_RONt {base['pooled_RONt']:6.1f}->{inj['pooled_RONt']:6.1f} "
                     f"(d={inj['pooled_RONt']-base['pooled_RONt']:+6.1f}) | mean_Ra "
                     f"{base['mean_Ra']:6.1f}->{inj['mean_Ra']:6.1f} (d={inj['mean_Ra']-base['mean_Ra']:+6.1f})")

    table = pd.read_csv(RES / "bearing_ball_1_waxed7_s4_auto_h8_close" / "profile_analysis.csv")
    lines += ["", "== REVOLUTION CORRELATIONS (A4 kept revs, 0.5-deg bins) =="]
    sweeps = sorted(table["sweep_index"].unique())
    for i, s1 in enumerate(sweeps):
        for s2 in sweeps[i + 1:]:
            g1, g2 = table[table.sweep_index == s1], table[table.sweep_index == s2]
            _, v1 = P.bin_sweep_by_angle(g1["angle_deg"], g1["smoothed_profile_nm"], 0.5)
            _, v2 = P.bin_sweep_by_angle(g2["angle_deg"], g2["smoothed_profile_nm"], 0.5)
            m = np.isfinite(v1) & np.isfinite(v2)
            if m.sum() > 100:
                lines.append(f"rev {int(s1)} vs {int(s2)}: r={np.corrcoef(v1[m], v2[m])[0,1]:.3f}")

    report = "\n".join(lines)
    print(report)
    (OUT / "review_part_b.txt").write_text(report + "\n")


if __name__ == "__main__":
    main()
