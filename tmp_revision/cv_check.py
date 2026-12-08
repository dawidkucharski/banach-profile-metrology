"""CV definitions check for the descriptor-family sentence.

Two definitions compared per descriptor:
  total  : SD of the 8 session values / grand mean (includes between-ball)
  pooled : pooled within-ball session SD / grand mean
Manuscript sentence used: Ra 28 %, peak metrics (RONt, Rz, L_inf) 44-49 %.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

df = pd.read_csv("results/bearing_ball_profile_analysis/balls_summary.csv")
sub = df[df.variant.str.endswith("_auto_h8_close")].copy()
print("sessions found:", len(sub))
print(sub[["ball", "session", "kept_sweeps"]].to_string(index=False))

cols = {
    "Ra": "mean_profile_Ra_nm",
    "RONq": "mean_profile_roundness_RONq_nm",
    "RONt": "mean_profile_roundness_RONt_nm",
    "L_inf": "mean_profile_banach_linf_nm",
}

print("\ndescriptor | grand mean | SD(all 8) | CV_total % | pooled SD | CV_pooled %")
for name, c in cols.items():
    v = sub[c].to_numpy(float)
    b1 = sub[sub.ball == 1][c].to_numpy(float)
    b2 = sub[sub.ball == 2][c].to_numpy(float)
    n1, n2 = len(b1), len(b2)
    sp = np.sqrt(((n1 - 1) * np.var(b1, ddof=1) + (n2 - 1) * np.var(b2, ddof=1))
                 / (n1 + n2 - 2))
    gm = v.mean()
    cv_tot = 100 * v.std(ddof=1) / gm
    cv_pool = 100 * sp / gm
    print(f"{name:9s} | {gm:9.2f} | {v.std(ddof=1):9.2f} | {cv_tot:7.1f} "
          f"| {sp:9.2f} | {cv_pool:8.1f}")
