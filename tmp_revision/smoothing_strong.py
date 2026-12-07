"""Stronger-than-production smoothing sweep on the shipped residuals."""
import json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.interpolate import UnivariateSpline
import sys
sys.path.insert(0, "scripts")
import reconstruct_radial_profile_sequence as P

RES = Path("results/bearing_ball_profile_analysis")
DIRS = {
    "A2": "bearing_ball_1_waxed7_repeat_auto_h8_close",
    "A3": "bearing_ball_1_waxed7_s3_auto_h8_close",
    "A4": "bearing_ball_1_waxed7_s4_auto_h8_close",
    "A5": "bearing_ball_1_waxed7_s5_auto_h8_close",
    "B1": "bearing_ball_2_waxed7_auto_h8_close",
    "B2": "bearing_ball_2_waxed7_s2_auto_h8_close",
    "B3": "bearing_ball_2_waxed7_s3_auto_h8_close",
    "B4": "bearing_ball_2_waxed7_s4_auto_h8_close",
}
out = {}
for label, d in DIRS.items():
    t = pd.read_csv(RES / d / "profile_analysis.csv")
    res = t["detrended_residual_nm"].to_numpy(np.float64)
    ang = t["angle_deg"].to_numpy(np.float64)
    swp = t["sweep_index"].to_numpy(np.int64)
    valid = np.isfinite(res)
    N = valid.sum(); var = np.nanvar(res[valid])
    base = np.sqrt(np.nanmean(res**2))
    rows = []
    for c in (1.0, 10.0, 100.0):
        x = np.arange(res.size, dtype=np.float64)
        s = max(1e-9, c * 0.01 * N * var)
        sm = UnivariateSpline(x[valid], res[valid], s=s, k=3)(x)
        sm -= np.nanmean(sm)
        frame = pd.DataFrame({"angle_deg": ang, "sweep_index": swp, "smoothed_profile_nm": sm})
        _, mean = P.binned_sweep_mean(frame, "smoothed_profile_nm", bin_deg=0.5)
        mean = mean - np.nanmean(mean)
        rows.append({"c": c, "mean_RONt": float(np.nanmax(mean)-np.nanmin(mean)),
                     "mean_RONq": float(np.sqrt(np.nanmean(mean**2))),
                     "mean_Ra": float(np.nanmean(np.abs(mean)))})
    out[label] = rows
    print(label, "residual RONq (pre-smooth) =", round(base,1),
          "|", {r["c"]: round(r["mean_Ra"],1) for r in rows},
          "RONt:", {r["c"]: round(r["mean_RONt"],1) for r in rows})
Path("tmp_revision/smoothing_strong.json").write_text(json.dumps(out, indent=2))
