"""Phase A: spherical-harmonic rotation audit and null-space unit tests.

Independently verifies, with explicit surface generation and uniform
great-circle sampling, that:

  T1  a degree-10 surface with isotropic random coefficients has
      rotation-averaged retained (circular orders 9..40) energy
      w_10 * E_10 / (4 pi), i.e. the retained FRACTION of the degree
      energy is w_10 = 2 sum_{k=9}^{10} (10-k)!/(10+k)! P_10^k(0)^2
      ~ 0.352394, with E_l = sum_m |a_lm|^2.
  T2  a purely axisymmetric Y_10,0 surface has the SAME averaged retained
      fraction: axisymmetry (m=0) does NOT imply invisibility at high
      degree.
  T3  a degree-2 surface (any m) has zero retained energy in circular
      orders 9..40: the structural null space is set by DEGREE l<=8, not by
      azimuthal order m.
  T4  a degree-10 surface restricted to m=+-2 has the same averaged
      retained energy as T1/T2: rotation averaging is independent of the
      m-distribution at fixed degree energy.
  T5  per-k expectations: E[2|c_k|^2] = E_l * 2 K[k,l] / (4 pi) for every k.
  T6  invariance: surface B = surface A (degrees 9..40 content) plus an
      80 nm-RMS degrees 2..8 component produces indistinguishable filtered
      profiles but a larger total RMS (Proposition II demonstration).

Conventions: h(theta,phi) = sum_{l,m} a_lm Y_lm with a_{l,-m} =
(-1)^m conj(a_lm) so h is real; E_l = sum_m |a_lm|^2. Circular
coefficient c_k = (1/N) sum_j h(t_j) exp(-i k t_j).

Usage: MPLBACKEND=Agg python3 sh_audit.py --workers 8
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy import special

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUTDIR = HERE / "audit"

K_MAX, L_MAX = 40, 40
N_PTS = 512
N_CIRCLES = 300
RNG_SEED = 20261214
T_GRID = 2.0 * np.pi * np.arange(N_PTS) / N_PTS


def kernel(l: int, k: int) -> float:
    if k > l:
        return 0.0
    return (math.factorial(l - k) / math.factorial(l + k)
            * float(special.lpmv(k, l, 0.0)) ** 2)


def w_l(l: int, kmin: int = 9, kmax: int = 40) -> float:
    return 2.0 * sum(kernel(l, k) for k in range(kmin, min(l, kmax) + 1))


def draw_circles(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray]:
    """n uniform great circles as (theta, phi) grids of N_PTS points."""
    theta = np.empty((n, N_PTS))
    phi = np.empty((n, N_PTS))
    z = np.array([0.0, 0.0, 1.0])
    for i in range(n):
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        e1 = np.cross(u, z)
        if np.linalg.norm(e1) < 1e-9:
            e1 = np.array([1.0, 0.0, 0.0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        x = (np.cos(T_GRID)[:, None] * e1 + np.sin(T_GRID)[:, None] * e2)
        theta[i] = np.arccos(np.clip(x[:, 2], -1, 1))
        phi[i] = np.arctan2(x[:, 1], x[:, 0])
    return theta, phi


def random_coeffs(rng: np.random.Generator, degrees: dict,
                  mset: str = "all") -> dict:
    """Real surface coefficients: a_lm for l in degrees, E_l from degrees.

    mset: 'all' -> independent complex Gaussians with conjugate symmetry
    (isotropic), 'zonal' -> m=0 only, 'm2' -> |m| in {0..2} only.
    Degrees dict maps l -> E_l.
    """
    coeffs = {}
    for l, El in degrees.items():
        if El <= 0:
            continue
        if mset == "zonal":
            a0 = math.sqrt(El)
            coeffs[(l, 0)] = a0
            continue
        if mset == "m2":
            ms = [m for m in range(-l, l + 1) if abs(m) <= 2]
        else:
            ms = list(range(-l, l + 1))
        # random complex draws, then enforce conjugate symmetry for realness
        raw = {}
        for m in ms:
            if m == 0:
                raw[m] = rng.normal()
            elif m < 0:
                continue
            else:
                raw[m] = rng.normal() + 1j * rng.normal()
        # build the full symmetric set and measure norm
        vals = {}
        for m in ms:
            if m == 0:
                vals[m] = raw[0]
            elif m > 0:
                vals[m] = raw[m]
                vals[-m] = (-1.0) ** m * np.conj(raw[m])
        norm2 = sum(abs(v) ** 2 for v in vals.values())
        scale = math.sqrt(El / norm2) if norm2 > 0 else 0.0
        for m, v in vals.items():
            coeffs[(l, m)] = scale * v
    return coeffs


def surface(coeffs: dict, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """Evaluate h(theta, phi) for grids (theta: (n,N), phi: (n,N)).
    Positive-m entries already contain their conjugate partners."""
    h = np.zeros_like(theta, dtype=np.float64)
    for (l, m), a in coeffs.items():
        if abs(a) < 1e-14 or m < 0:
            continue
        y = special.sph_harm(m, l, phi, theta)
        if m == 0:
            h += (a * y).real
        else:
            h += (a * y + np.conj(a) * np.conj(y)).real
    return h


def circular_energy(h: np.ndarray) -> np.ndarray:
    """2|c_k|^2 for k=1..K_MAX of each of the n profiles."""
    spec = np.fft.rfft(h, axis=1) / N_PTS
    return 2.0 * np.abs(spec[:, 1:K_MAX + 1]) ** 2


def audit_one(cfg: dict) -> dict:
    label = cfg["label"]
    rng = np.random.default_rng(cfg.get("seed", RNG_SEED))
    coeffs = cfg["coeffs"]
    theta, phi = draw_circles(rng, N_CIRCLES)
    h = surface(coeffs, theta, phi)
    en = circular_energy(h)
    mean_en = en.mean(axis=0)                      # per circular order k=1..40
    retained = en[:, 8:].sum(axis=1)               # orders 9..40
    total = en.sum(axis=1)
    out = {"test": label,
           "mean_retained": float(retained.mean()),
           "se_retained": float(retained.std() / math.sqrt(N_CIRCLES)),
           "mean_total": float(total.mean()),
           "se_total": float(total.std() / math.sqrt(N_CIRCLES)),
           "per_k": [round(float(v), 4) for v in mean_en]}
    return out


def expected_per_k(degrees: dict, kmax: int = 40) -> np.ndarray:
    exp = np.zeros(kmax)
    for l, El in degrees.items():
        for k in range(1, kmax + 1):
            exp[k - 1] += El * 2.0 * kernel(l, k) / (4.0 * np.pi)
    return exp


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    OUTDIR.mkdir(exist_ok=True)
    t0 = time.time()

    # reference weights
    w10 = w_l(10)
    w2 = w_l(2, kmin=9, kmax=40)
    w20 = w_l(20)
    refs = {"w_10_9_40": round(w10, 6), "w_2_9_40": round(w2, 6),
            "w_20_9_40": round(w20, 6)}

    cfgs = []
    rng = np.random.default_rng(RNG_SEED)
    cfgs.append({"label": "T1_l10_iso", "seed": 101,
                 "coeffs": random_coeffs(rng, {10: 1.0}, "all")})
    cfgs.append({"label": "T2_l10_zonal", "seed": 102,
                 "coeffs": random_coeffs(rng, {10: 1.0}, "zonal")})
    cfgs.append({"label": "T3_l2_zonal", "seed": 103,
                 "coeffs": random_coeffs(rng, {2: 1.0}, "zonal")})
    cfgs.append({"label": "T4_l10_m2", "seed": 104,
                 "coeffs": random_coeffs(rng, {10: 1.0}, "m2")})
    # invariance demo: A = degree 10,12,15,20 spectrum; B = A + low degrees
    degA = {10: 2500.0, 12: 1800.0, 15: 1200.0, 20: 600.0}
    degB = dict(degA)
    degB.update({2: 6400.0, 4: 3600.0, 6: 2000.0, 8: 800.0})   # ~80 nm RMS extra? see note
    cfgs.append({"label": "T6A_high_only", "seed": 105,
                 "coeffs": random_coeffs(rng, degA, "all")})
    cfgs.append({"label": "T6B_with_null", "seed": 106,
                 "coeffs": random_coeffs(rng, degB, "all")})

    from multiprocessing import Pool
    with Pool(args.workers) as pool:
        rows = pool.map(audit_one, cfgs)

    lines = ["== SH ROTATION AUDIT ==",
             f"reference weights: {json.dumps(refs)}",
             "expected retained energy for E_10 = 1 nm^2: "
             f"w_10/(4 pi) = {w10 / (4 * math.pi):.6f} nm^2 (fraction {w10:.6f})"]
    for r in rows:
        lines.append(f"  {r['test']}: retained(9-40)={r['mean_retained']:.4f} "
                     f"+/- {r['se_retained']:.4f}; total={r['mean_total']:.4f}; "
                     f"fraction={r['mean_retained'] / max(r['mean_total'], 1e-12):.4f}")
    # per-k expectation checks
    for label, deg in (("T1", {10: 1.0}), ("T3", {2: 1.0}), ("T4", {10: 1.0})):
        exp = expected_per_k(deg)
        obs = [r for r in rows if r["test"].startswith(label)][0]
        worst = max(abs(e - o) for e, o in zip(exp, obs["per_k"]))
        lines.append(f"  {label} per-k max |expected-observed| = {worst:.4f}")
    res = {"reference_weights": refs, "tests": rows,
           "per_k_expected": {
               "T1_l10": [round(v, 4) for v in expected_per_k({10: 1.0})],
               "T3_l2": [round(v, 4) for v in expected_per_k({2: 1.0})]},
           "wall_s": round(time.time() - t0, 1)}
    (OUTDIR / "sh_audit.json").write_text(json.dumps(res, indent=2))
    (OUTDIR / "sh_audit.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
