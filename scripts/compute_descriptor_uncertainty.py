"""Uncertainty budget for bearing-ball descriptors: Type A + Type B via Monte Carlo.

Type A (already in metrics.json): revolution-to-revolution repeatability
(Student-t standard uncertainties).

Type B (systematic, propagated here by Monte Carlo over the descriptor
computation):
  1. height-scale calibration  u = 5 %        (independent ring-flow cross-check
     agreement, decoded vs image-derived slip steps)
  2. laser wavelength           u = 1 nm / 532 nm (stabilised laser pointer)
  3. stage angle                u = 0.0003 deg (interpolated position spec)
  4. per-frame angle jitter      u = 0.0003 deg (encoder noise from the
     synchronised position log; second-difference std 6.2e-4 / sqrt(6))
  5. residual per-revolution closure drift u = 100 nm per revolution (scatter of
     the 360-400 deg overlap closure estimate, IQR <= 144 nm)

Each realisation perturbs the fitted profiles with draws from these
distributions and recomputes every descriptor (pooled and mean-profile). The
Monte Carlo standard deviation is the Type-B contribution; combined standard
uncertainty u_c = sqrt(u_A^2 + u_MC^2), expanded with k = 2.

Output: <folder>/uncertainty_budget.json + printed table.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))

import reconstruct_radial_profile_sequence as P  # noqa: E402

POOLED_KEYS = [
    "roundness_RONt_nm", "roundness_RONq_nm",
    "profile_smoothed_Ra_nm", "profile_smoothed_Rq_nm", "profile_smoothed_Rz_nm",
    "banach_l1_mean_nm", "banach_l2_rms_nm", "banach_linf_nm",
    "banach_bv_total_variation_nm", "banach_w12_norm_nm",
]
MEAN_KEYS = [
    "mean_profile_roundness_RONt_nm", "mean_profile_roundness_RONq_nm",
    "mean_profile_Ra_nm", "mean_profile_Rq_nm", "mean_profile_Rz_nm",
    "mean_profile_banach_l1_mean_nm", "mean_profile_banach_l2_rms_nm",
    "mean_profile_banach_linf_nm", "mean_profile_banach_bv_total_variation_nm",
    "mean_profile_banach_w12_norm_nm",
]


def mean_banach(profile: np.ndarray) -> dict:
    finite = profile[np.isfinite(profile)]
    centred = finite - float(np.mean(finite))
    gradient = np.gradient(centred, 0.5)
    total_variation = float(np.sum(np.abs(np.diff(centred))))
    l2 = float(np.sqrt(np.mean(centred**2)))
    gradient_seminorm = float(np.sqrt(np.mean(gradient**2)))
    return {
        "mean_profile_banach_l1_mean_nm": float(np.mean(np.abs(centred))),
        "mean_profile_banach_l2_rms_nm": l2,
        "mean_profile_banach_linf_nm": float(np.max(np.abs(centred))),
        "mean_profile_banach_bv_total_variation_nm": total_variation,
        "mean_profile_banach_w12_norm_nm": float(np.sqrt(l2**2 + gradient_seminorm**2)),
    }


def descriptors_of(res: np.ndarray, sm: np.ndarray, angle: np.ndarray, sweep: np.ndarray) -> dict:
    out: dict = {
        "roundness_RONt_nm": float(np.nanmax(res) - np.nanmin(res)),
        "roundness_RONq_nm": float(np.sqrt(np.nanmean(res**2))),
    }
    out.update(P.profile_metrics(sm, prefix="profile_smoothed"))
    out.update(P.banach_profile_descriptors(sm))
    frame = pd.DataFrame({"angle_deg": angle, "sweep_index": sweep, "smoothed_profile_nm": sm})
    _, mean_profile = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
    mean_profile = mean_profile - float(np.nanmean(mean_profile))
    out.update(P.profile_metrics(mean_profile, prefix="mean_profile"))
    centred = mean_profile[np.isfinite(mean_profile)]
    out.update({
        "mean_profile_roundness_RONt_nm": float(np.nanmax(centred) - np.nanmin(centred)),
        "mean_profile_roundness_RONq_nm": float(np.sqrt(np.nanmean(centred**2))),
    })
    out.update(mean_banach(mean_profile))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant", default="results/bearing_ball_profile_analysis/bearing_ball_1_waxed7_no_sweep01_h8_close")
    parser.add_argument("--n-mc", type=int, default=400)
    parser.add_argument("--seed", type=int, default=20261116)
    parser.add_argument("--dump-samples", default="", help="Write the raw MC samples to this JSON file (for coverage checks)")
    args = parser.parse_args()

    folder = Path(args.variant)
    table = pd.read_csv(folder / "profile_analysis.csv")
    metrics = json.load(open(folder / "metrics.json"))
    res = table["detrended_residual_nm"].to_numpy(dtype=np.float64)
    sm = table["smoothed_profile_nm"].to_numpy(dtype=np.float64)
    angle = table["angle_deg"].to_numpy(dtype=np.float64)
    sweep = table["sweep_index"].to_numpy(dtype=np.int64)

    rng = np.random.default_rng(args.seed)
    u_scale = float(np.sqrt(0.05**2 + (1.0 / 532.0) ** 2))  # height scale + wavelength
    u_angle_deg = 0.0003
    u_angle_jitter_deg = 0.0003  # per-frame encoder noise from the position log
    u_closure_per_rev_nm = 100.0

    all_keys = POOLED_KEYS + MEAN_KEYS
    mc_samples = {key: [] for key in all_keys}
    for _ in range(args.n_mc):
        scale = float(rng.normal(1.0, u_scale))
        delta_angle = float(rng.normal(0.0, u_angle_deg))
        jitter = rng.normal(0.0, u_angle_jitter_deg, size=angle.shape)
        angle_pert = (angle + delta_angle + jitter) % 360.0
        res_p = res * scale
        sm_p = sm * scale
        for sw in np.unique(sweep):
            rows = np.nonzero(sweep == sw)[0]
            drift = float(rng.normal(0.0, u_closure_per_rev_nm))
            ramp = drift * (angle[rows] - float(np.min(angle[rows]))) / 360.0
            res_p[rows] += ramp
            sm_p[rows] += ramp
        values = descriptors_of(res_p, sm_p, angle_pert, sweep)
        for key in all_keys:
            mc_samples[key].append(values.get(key, np.nan))

    budget = {}
    print(f"{'descriptor':42s} {'u_A':>8s} {'u_B(MC)':>9s} {'u_c':>8s} {'U95(k=2)':>9s}")
    for key in all_keys:
        samples = np.array([v for v in mc_samples[key] if np.isfinite(v)], dtype=np.float64)
        if samples.size < 50:
            continue
        u_mc = float(np.std(samples))
        u_a = float(metrics.get(f"{key}_standard_uncertainty", np.nan))
        if not np.isfinite(u_a):
            u_a = 0.0
        u_c = float(np.sqrt(u_a**2 + u_mc**2))
        budget[key] = {"u_A_nm": u_a, "u_B_mc_nm": u_mc, "u_c_nm": u_c, "U95_k2_nm": 2.0 * u_c}
        print(f"{key:42s} {u_a:8.1f} {u_mc:9.1f} {u_c:8.1f} {2.0 * u_c:9.1f}")
    (folder / "uncertainty_budget.json").write_text(json.dumps(budget, indent=2))
    if args.dump_samples:
        with open(args.dump_samples, "w") as handle:
            json.dump(mc_samples, handle)
    # merge the combined expanded uncertainty into metrics.json (additive keys)
    # so the figure writers and summary tables pick up the Type A+B values
    for key, values in budget.items():
        metrics[f"{key}_combined_expanded_uncertainty_95"] = values["U95_k2_nm"]
        metrics[f"{key}_combined_standard_uncertainty"] = values["u_c_nm"]
    with (folder / "metrics.json").open("w", encoding="utf-8") as handle:
        json.dump(metrics, handle, indent=2)
    print(f"\nwritten to {folder / 'uncertainty_budget.json'}")
    print(f"combined U95 merged into {folder / 'metrics.json'}")


if __name__ == "__main__":
    main()
