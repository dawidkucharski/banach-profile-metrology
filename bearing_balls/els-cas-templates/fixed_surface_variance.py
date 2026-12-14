"""Fixed-surface orientation-sampling variance of q = sum_{k>=9} 2|c_k|^2.

Distinguishes two statistical experiments (reviewer request):
  (a) Gaussian population ensemble: each draw is a new random surface;
      Var(q) = 4 sum_k sigma_k^4 (used in estimator_demo.py).
  (b) random orientations of one fixed surface: cross-order covariances
      do not vanish; Var(q) is computed by Monte Carlo over great circles
      of the fixed realisation (ball-1 model, seed 101, p=2.0).

Outputs: fixed_surface_variance.json / .txt
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261214)

SYS_INSERT = str(Path(__file__).resolve().parent)
import sys
sys.path.insert(0, SYS_INSERT)
from sphere_visualisation import kernel, degree_energies, realisation  # noqa: E402

NTH, NPHI = 180, 360
TH = np.linspace(0.0, np.pi, NTH)
PH = np.linspace(0.0, 2 * np.pi, NPHI, endpoint=False)
NPTS = 720
T = np.linspace(0.0, 2 * np.pi, NPTS, endpoint=False)


def main() -> None:
    K = kernel()
    E = degree_energies(1784.0, K)
    h = realisation(E, 101)

    N_CIRC = 5000
    qs = np.empty(N_CIRC)
    for i in range(N_CIRC):
        Q, _ = np.linalg.qr(RNG.standard_normal((3, 3)))
        u, v = Q[:, 0], Q[:, 1]
        p = np.outer(np.cos(T), u) + np.outer(np.sin(T), v)
        theta = np.arccos(np.clip(p[:, 2], -1.0, 1.0))
        phi = np.mod(np.arctan2(p[:, 1], p[:, 0]), 2 * np.pi)
        ti = theta / (np.pi / (NTH - 1))
        pj = phi / (2 * np.pi / (NPHI - 1))
        i0 = np.floor(ti).astype(int)
        i1 = np.minimum(i0 + 1, NTH - 1)
        j0 = np.floor(pj).astype(int)
        j1 = np.minimum(j0 + 1, NPHI - 1)
        ft = ti - i0
        fp = pj - j0
        vals = (h[i0, j0] * (1 - ft) * (1 - fp) + h[i1, j0] * ft * (1 - fp)
                + h[i0, j1] * (1 - ft) * fp + h[i1, j1] * ft * fp)
        c = np.fft.fft(vals) / NPTS
        qs[i] = 2 * np.sum(np.abs(c[9:41]) ** 2)

    mean_q = float(qs.mean())
    var_q = float(qs.var(ddof=1))
    ls = np.arange(9, 41)
    Et = np.array([E[int(l)] for l in ls])
    var_pop = float(4 * np.sum((Et @ K.T) ** 2))

    res = {
        "fixed_surface": {"n_circles": N_CIRC, "mean_q_nm2": round(mean_q, 1),
                          "var_q_nm4": round(var_q, 0),
                          "SE_n4_nm2": round(math.sqrt(var_q / 4), 0),
                          "N_10pct": round(var_q / (0.1 * mean_q) ** 2, 1),
                          "N_5pct": round(var_q / (0.05 * mean_q) ** 2, 1)},
        "gaussian_population": {"var_nm4": round(var_pop, 0),
                                "SE_n4_nm2": round(math.sqrt(var_pop / 4), 0),
                                "N_10pct": round(var_pop / (0.1 * mean_q) ** 2, 1)},
        "ratio_var": round(var_q / var_pop, 2)}
    (OUT / "fixed_surface_variance.json").write_text(json.dumps(res, indent=2))
    (OUT / "fixed_surface_variance.txt").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
