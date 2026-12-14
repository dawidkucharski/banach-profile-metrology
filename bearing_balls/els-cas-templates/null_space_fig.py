"""Null-space counterexample figure (lightweight, local).

Surface A: degrees 10, 12, 15, 20 (power-law-like energies).
Surface B: same degrees 9..40 content plus a hidden degrees 2..8
component (80 nm RMS). Under the ideal K=8 filter the rotation-averaged
retained energy is identical; the total RMS differs. Computed by
explicit great-circle sampling (200 uniform circles, 512 points).

Output: fig_null_space.pdf
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy import special

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
})

OUT = Path(__file__).resolve().parent
N_PTS, N_CIR = 512, 200
T = 2.0 * np.pi * np.arange(N_PTS) / N_PTS


def kernel(l: int, k: int) -> float:
    if k > l:
        return 0.0
    return (math.factorial(l - k) / math.factorial(l + k)
            * float(special.lpmv(k, l, 0.0)) ** 2)


def w_l(l: int, kmin: int = 9, kmax: int = 40) -> float:
    return 2.0 * sum(kernel(l, k) for k in range(kmin, min(l, kmax) + 1))


def make_coeffs(degrees: dict) -> dict:
    rng = np.random.default_rng(20261214)
    out = {}
    for l, El in degrees.items():
        for m in range(-l, l + 1):
            if m == 0:
                a = rng.normal()
            elif m < 0:
                continue
            else:
                a = rng.normal() + 1j * rng.normal()
            if m == 0:
                out[(l, 0)] = a
            else:
                out[(l, m)] = a
                out[(l, -m)] = (-1.0) ** m * np.conj(a)
    # normalise each degree to E_l
    for l, El in degrees.items():
        vals = {m: v for (ll, m), v in out.items() if ll == l}
        norm2 = sum(abs(v) ** 2 for v in vals.values())
        if norm2 > 0:
            s = math.sqrt(El / norm2)
            for m in vals:
                out[(l, m)] = s * out[(l, m)]
    return out


def surface(coeffs: dict, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    h = np.zeros_like(theta)
    for (l, m), a in coeffs.items():
        if m < 0:
            continue
        y = special.sph_harm(m, l, phi, theta)
        h += (a * y).real if m == 0 else (a * y + np.conj(a) * np.conj(y)).real
    return h


def retained_energy(coeffs: dict, rng) -> tuple[float, float]:
    """Rotation-averaged retained energy (orders 9..40) and total RMS."""
    theta = np.empty((N_CIR, N_PTS))
    phi = np.empty((N_CIR, N_PTS))
    z = np.array([0.0, 0.0, 1.0])
    for i in range(N_CIR):
        u = rng.normal(size=3); u /= np.linalg.norm(u)
        e1 = np.cross(u, z)
        if np.linalg.norm(e1) < 1e-9:
            e1 = np.array([1.0, 0.0, 0.0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u, e1)
        x = np.cos(T)[:, None] * e1 + np.sin(T)[:, None] * e2
        theta[i] = np.arccos(np.clip(x[:, 2], -1, 1))
        phi[i] = np.arctan2(x[:, 1], x[:, 0])
    h = surface(coeffs, theta, phi)
    spec = np.fft.rfft(h, axis=1) / N_PTS
    en = 2.0 * np.abs(spec[:, 1:41]) ** 2
    retained = en[:, 8:].sum(axis=1).mean()
    total_rms = math.sqrt(float((h ** 2).mean()))
    return retained, total_rms


def main() -> None:
    degA = {10: 2500.0, 12: 1800.0, 15: 1200.0, 20: 600.0}
    degB = dict(degA)
    degB.update({2: 6400.0, 4: 3600.0, 6: 2000.0, 8: 800.0})
    cA = make_coeffs(degA)
    cB = make_coeffs(degB)
    rng = np.random.default_rng(20261215)
    qA, sA = retained_energy(cA, rng)
    qB, sB = retained_energy(cB, np.random.default_rng(20261216))
    # observable RMS = sqrt(retained energy); hidden and total RMS in the
    # E_l = sum|a|^2/(4 pi) convention
    s_obs_A = math.sqrt(qA)
    s_null_B = math.sqrt(sum(degB[l] for l in (2, 4, 6, 8)) / (4 * math.pi))
    fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.6))
    ax[0].bar([0, 1], [qA, qB], color=["#2b6cb0", "#dd6b20"])
    ax[0].set_ylabel("retained energy $Q_8$ (nm$^2$)")
    ax[0].set_xticks([0, 1])
    ax[0].set_xticklabels(["A", "B"])
    ax[1].bar([0, 1], [sA, sB], color=["#2b6cb0", "#dd6b20"])
    ax[1].set_ylabel("total spherical RMS (nm)")
    ax[1].set_xticks([0, 1])
    ax[1].set_xticklabels(["A", "B"])
    for a in ax:
        a.grid(alpha=0.3, axis="y", lw=0.4)
    fig.suptitle("Null-space counterexample: identical filtered statistics, "
                 "different total RMS", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(OUT / "fig_null_space.pdf")
    plt.close(fig)
    print(f"A: Q8={qA:.1f} nm^2, observable RMS={s_obs_A:.1f} nm, "
          f"S_tot={sA:.1f} nm")
    print(f"B: Q8={qB:.1f} nm^2, hidden null RMS={s_null_B:.1f} nm, "
          f"S_tot={sB:.1f} nm")
    print(f"Q8 difference: {abs(qA - qB):.1f} nm^2 "
          f"(expected 0, MC noise)")


if __name__ == "__main__":
    main()
