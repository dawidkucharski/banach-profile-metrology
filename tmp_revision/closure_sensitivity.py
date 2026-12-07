"""Sensitivity of u_B (Type B) to the assumed residual closure-drift
uncertainty (100, 300, 1000 nm/rev) for A4 and B3."""
import json
import numpy as np
import pandas as pd
import sys
sys.path.insert(0, "scripts")
import compute_descriptor_uncertainty as C

RES = "results/bearing_ball_profile_analysis"
for label, folder in [("A4", "bearing_ball_1_waxed7_s4_auto_h8_close"),
                      ("B3", "bearing_ball_2_waxed7_s3_auto_h8_close")]:
    table = pd.read_csv(f"{RES}/{folder}/profile_analysis.csv")
    res = table["detrended_residual_nm"].to_numpy(np.float64)
    sm = table["smoothed_profile_nm"].to_numpy(np.float64)
    angle = table["angle_deg"].to_numpy(np.float64)
    sweep = table["sweep_index"].to_numpy(np.int64)
    rng = np.random.default_rng(20261207)
    u_scale = float(np.sqrt(0.05**2 + (1.0/532.0)**2))
    print(f"== {label}")
    for u_closure in (100.0, 300.0, 1000.0):
        vals = []
        for _ in range(2000):
            scale = float(rng.normal(1.0, u_scale))
            angle_pert = (angle + float(rng.normal(0.0, 0.0003))
                          + rng.normal(0.0, 0.0003, size=angle.shape)) % 360.0
            res_p = res * scale
            sm_p = sm * scale
            for sw in np.unique(sweep):
                rows = np.nonzero(sweep == sw)[0]
                ramp = float(rng.normal(0.0, u_closure)) * (angle[rows] - np.min(angle[rows])) / 360.0
                res_p[rows] += ramp
                sm_p[rows] += ramp
            vals.append(C.descriptors_of(res_p, sm_p, angle_pert, sweep)["mean_profile_Ra_nm"])
        vals = np.array(vals)
        print(f"  u_closure={u_closure:5.0f} nm/rev: u_B(mean Ra)={np.std(vals):.2f} nm, "
              f"p2.5-p97.5={np.percentile(vals,2.5):.1f}-{np.percentile(vals,97.5):.1f}")
