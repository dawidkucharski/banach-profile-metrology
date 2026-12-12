"""Rotation-averaged observable spherical-form content (journal-v1.0).

Treating each retained session as an independent random equator,
S2_hat = mean over sessions of RONq^2(mean profile) estimates
sum_{l>=9} w_l E_l (the observable weighted spherical-form content).
Reports per-ball estimates with standard errors, bootstrap CI and a
Welch comparison. Deterministic seed.

Outputs: observable_content.json / .txt
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy import stats

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261212)

SESSIONS = {
    1: ["A2", "A3", "A4", "A5"],
    2: ["B1", "B2", "B3", "B4"],
}


def main() -> None:
    spec = json.loads((OUT / "spectral_orders.json").read_text())
    rows, lines = {}, ["== ROTATION-AVERAGED OBSERVABLE FORM CONTENT =="]
    for ball, labs in SESSIONS.items():
        v = np.array([spec[l]["ronq_mean_nm"] ** 2 for l in labs])
        n = len(v)
        m = float(v.mean())
        se = float(v.std(ddof=1) / np.sqrt(n))
        boot = np.array([RNG.choice(v, size=n, replace=True).mean()
                         for _ in range(200000)])
        ci = (float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5)))
        rows[str(ball)] = {"S2_hat_nm2": round(m, 1), "SE_nm2": round(se, 1),
                           "boot95_ci_nm2": [round(c, 1) for c in ci],
                           "rms_proxy_nm": round(float(np.sqrt(m)), 1),
                           "n_sessions": n}
        lines.append(f"  ball {ball}: S2_hat={m:.0f} nm^2  SE={se:.0f} nm^2  "
                     f"boot95CI=({ci[0]:.0f}, {ci[1]:.0f}) nm^2  "
                     f"RMS proxy={np.sqrt(m):.1f} nm (n={n})")
    v1 = np.array([spec[l]["ronq_mean_nm"] ** 2 for l in SESSIONS[1]])
    v2 = np.array([spec[l]["ronq_mean_nm"] ** 2 for l in SESSIONS[2]])
    t, p = stats.ttest_ind(v1, v2, equal_var=False)
    rows["welch"] = {"t": round(float(t), 2), "p": round(float(p), 3)}
    lines.append(f"  Welch two-ball: t={t:.2f}, p={p:.3f}")
    (OUT / "observable_content.json").write_text(json.dumps(rows, indent=2))
    (OUT / "observable_content.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
