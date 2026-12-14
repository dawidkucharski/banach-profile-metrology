"""Distribution of orientation-sampling variance across multiple fixed
surfaces with the SAME degree spectrum but different coefficient
structures.

For S fixed surfaces drawn from the ball-1 degree spectrum (slope 2.0,
normalised to the measured observable energy), Monte Carlo over N
equators per surface estimates the orientation-sampling variance of
q = sum_{k>=9} 2|c_k|^2. Reports the distribution of that variance and
its ratio to the Gaussian-population formula 4 sum sigma_k^4.

Outputs: fixed_surface_multi.json/.txt
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy import special

HERE = Path(__file__).resolve().parent
OUTDIR = HERE

L_MIN, L_MAX, K_MIN = 9, 40, 9
LS = np.arange(L_MIN, L_MAX + 1)
NK = len(LS)
NPTS = 720
S_SURFACES = 20
N_EQUATORS = 5000
Q_TARGET = 1784.0
SLOPE = 2.0


def kernel() -> np.ndarray:
    K = np.zeros((NK, NK))
    for i, k in enumerate(LS):
        for j, l in enumerate(LS[i:], start=i):
            K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                       * float(special.lpmv(k, l, 0.0)) ** 2)
    return K


K = kernel()
W = 2 * K.sum(axis=0)


NPTS = 360
S_SURFACES = 6
N_EQUATORS = 1500
Q_TARGET = 1784.0
SLOPE = 2.0
NTH, NPHI = 180, 360


def surface_grid(a: dict) -> np.ndarray:
    """Surface on a (theta, phi) grid, real."""
    th = np.linspace(0.0, np.pi, NTH)
    ph = np.linspace(0.0, 2.0 * np.pi, NPHI, endpoint=False)
    TT, PP = np.meshgrid(th, ph, indexing="ij")
    h = np.zeros_like(TT)
    for (l, m), val in a.items():
        y = special.sph_harm(m, l, PP, TT)
        h += (val * y).real if m == 0 else (val * y + np.conj(val) * np.conj(y)).real
    return h


def draw_equators(grid: np.ndarray, n: int, rng) -> np.ndarray:
    """n equatorial profiles sampled from the surface grid."""
    from scipy.ndimage import map_coordinates
    t = 2.0 * np.pi * np.arange(NPTS) / NPTS
    out = np.zeros((n, NPTS))
    z = np.array([0.0, 0.0, 1.0])
    for i in range(n):
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        e1 = np.cross(u, z)
        if np.linalg.norm(e1) < 1e-9:
            e1 = np.array([1.0, 0.0, 0.0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        x = np.cos(t)[:, None] * e1 + np.sin(t)[:, None] * e2
        th = np.arccos(np.clip(x[:, 2], -1, 1))
        ph = np.arctan2(x[:, 1], x[:, 0]) % (2 * np.pi)
        r_i = th / np.pi * (NTH - 1)
        c_i = ph / (2 * np.pi) * NPHI
        coords = np.vstack([r_i, c_i])
        out[i] = map_coordinates(grid, coords, order=1, mode="wrap")
    return out


def surface_coeffs(E: dict, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    out = {}
    for l, El in E.items():
        var = 4.0 * np.pi * El / (2 * l + 1)
        out[(l, 0)] = rng.normal(0.0, math.sqrt(var))
        for m in range(1, l + 1):
            a = (rng.normal(0.0, math.sqrt(var / 2))
                 + 1j * rng.normal(0.0, math.sqrt(var / 2)))
            out[(l, m)] = a
    return out


def main() -> None:
    C = Q_TARGET / np.sum(W * LS ** (-SLOPE))
    E = {int(l): C * l ** (-SLOPE) for l in LS}
    sig2 = np.array([sum(E[int(l)] * K[i, j] for j, l in enumerate(LS))
                     for i in range(NK)])
    var_pop = 4.0 * float(np.sum(sig2 ** 2))
    vars_fixed = []
    seeds = [101] + [20261214 + s for s in range(S_SURFACES)]
    for s in seeds:
        a = surface_coeffs(E, s)
        grid = surface_grid(a)
        rng = np.random.default_rng(20261300 + s % 100)
        h = draw_equators(grid, N_EQUATORS, rng)
        spec = np.fft.rfft(h, axis=1) / NPTS
        q = 2.0 * np.sum(np.abs(spec[:, K_MIN:]) ** 2, axis=1)
        vars_fixed.append(float(np.var(q, ddof=1)))
    vars_fixed = np.array(vars_fixed)
    ratios = vars_fixed / var_pop
    lines = ["== MULTIPLE FIXED SURFACES, SAME DEGREE SPECTRUM ==",
             f"population formula 4 sum sigma_k^4 = {var_pop:.0f} nm^4",
             f"fixed-surface variance over {len(seeds)} surfaces: "
             f"median {np.median(vars_fixed):.0f}, "
             f"IQR {np.percentile(vars_fixed, 25):.0f}-"
             f"{np.percentile(vars_fixed, 75):.0f}, "
             f"range {vars_fixed.min():.0f}-{vars_fixed.max():.0f} nm^4",
             f"ratio to population formula: median {np.median(ratios):.2f}, "
             f"IQR {np.percentile(ratios, 25):.2f}-"
             f"{np.percentile(ratios, 75):.2f}, "
             f"range {ratios.min():.2f}-{ratios.max():.2f}"]
    res = {"var_population_nm4": var_pop,
           "vars_fixed_nm4": [round(v, 0) for v in vars_fixed],
           "ratios": [round(float(r), 3) for r in ratios],
           "ratio_median": round(float(np.median(ratios)), 3),
           "ratio_iqr": [round(float(np.percentile(ratios, 25)), 3),
                         round(float(np.percentile(ratios, 75)), 3)]}
    (OUTDIR / "fixed_surface_multi.json").write_text(json.dumps(res, indent=2))
    (OUTDIR / "fixed_surface_multi.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
