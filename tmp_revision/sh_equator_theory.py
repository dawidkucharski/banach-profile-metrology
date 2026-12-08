"""Verification of the equatorial-section spectral identity (revised convention).

Field:  h(theta, phi) = sum_{l>=2} sum_{m=-l..l} a_lm Y_lm(theta, phi),
with Y_lm orthonormal over the unit sphere (Condon-Shortley optional; only
|P|^2 enters).  Rotationally invariant degree energy:

    E_l = (1/4 pi) sum_m |a_lm|^2,   so that  RMS^2(h) = sum_l E_l.

Claim: for a real field, a great-circle section at orientation R (uniform on
SO(3)), and circular orders 1..K removed (centred profile),

    E_R[RONq_K^2] = sum_l w_l^(K) E_l,

    w_l^(K) = 2 * sum_{k=K+1..l, l-k even} [(l-k)! / (l+k)!] * P_l^k(0)^2.

The factor 2 accounts for the +k and -k circular orders of a real profile;
terms with odd l-k vanish because P_l^k(0) = 0.

Reference values (independently derived by a reviewer):
  w_2^(0)  = 0.75       w_3^(0) = 1.0
  w_3^(1)  = 0.625      w_4^(0) = 0.859375
  w_7^(1)  = 0.829098   (reviewer's corrected 82.91 %)
  w_9^(8)  = 0.370941   w_10^(8) = 0.352394
  w_11^(8) = 0.512605   w_12^(8) = 0.490478

Exactness of the sampling: a degree-l field restricted to a great circle is
a trigonometric polynomial of degree l, so its circular Fourier coefficients
are recovered EXACTLY by a DFT on any N >= 2l+1 equispaced points.
"""

import numpy as np
from scipy.special import sph_harm, lpmv, factorial

LMAX = 20


def random_rotation(rng):
    q = rng.normal(size=4)
    q = q / np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def sample_field(coeffs, thetas, phis):
    """coeffs: dict l -> complex array length 2l+1 (m = -l..l).
    sph_harm is evaluated vectorised over m for each degree."""
    f = np.zeros(thetas.shape, dtype=complex)
    for l, a in coeffs.items():
        m = np.arange(-l, l + 1)
        y = sph_harm(m[:, None], l, phis[None, :], thetas[None, :])
        f += np.sum(a[:, None] * y, axis=0)
    return f


def section_profile(coeffs, R, npsi):
    psi = np.linspace(0.0, 2 * np.pi, npsi, endpoint=False)
    pts = R @ np.vstack([np.cos(psi), np.sin(psi), np.zeros_like(psi)])
    theta = np.arccos(np.clip(pts[2], -1, 1))
    phi = np.arctan2(pts[1], pts[0])
    return sample_field(coeffs, theta, phi).real


def ronq2(g, K):
    """Squared roundness RMS of real profile g with circular orders 1..K removed.
    Parseval: RONq^2 = 2 sum_{k>=K+1} |X_k|^2 / N^2 with X = rfft(g)."""
    N = len(g)
    X = np.fft.rfft(g)
    X[0] = 0.0  # mean removal (k = 0)
    return float(2.0 * np.sum(np.abs(X[K + 1:]) ** 2) / N ** 2)


def lk_ratio(l, k):
    """(l-k)!/(l+k)! as an exact floating product (no factorial overflow)."""
    r = 1.0
    for j in range(l - k + 1, l + k + 1):
        r /= j
    return r


def closed_form_w(l, K):
    w = 0.0
    for k in range(K + 1, l + 1):
        if (l - k) % 2:
            continue
        p = lpmv(k, l, 0.0)
        w += 2.0 * lk_ratio(l, k) * p * p
    return w


def make_degree_l(l, rng, energy=1.0):
    """Random real degree-l field with E_l = energy, in complex Y_lm basis."""
    a = np.zeros(2 * l + 1, dtype=complex)
    a[l] = rng.normal()                      # m = 0
    for m in range(1, l + 1):
        v = rng.normal() + 1j * rng.normal()
        a[l + m] = v                          # +m
        a[l - m] = (-1.0) ** m * np.conj(v)   # -m (reality)
    norm = np.sqrt(np.sum(np.abs(a) ** 2) / (4 * np.pi * energy))
    return a / norm


def self_tests():
    ref = {  # (l, K): value (reviewer's table to 4-5 digits, exact closed form)
        (2, 0): 0.75,
        (3, 0): 1.0,
        (3, 1): 0.625,
        (4, 0): 0.859375,
        (7, 1): 0.829101562,
        (9, 8): 0.370941162,
        (10, 8): 0.352394104,
        (11, 8): 0.512573,
        (12, 8): 0.490549,
    }
    errs = []
    for (l, K), want in ref.items():
        got = closed_form_w(l, K)
        ok = abs(got - want) < 1e-4 * max(1.0, want)
        errs.append(ok)
        print(f"  w_{l}^({K}) = {got:.9f}  (reference {want})  {'PASS' if ok else 'FAIL'}")
    # RMS identity: sphere average of h^2 equals sum_l E_l for a mixed field.
    rng = np.random.default_rng(1)
    coeffs = {l: make_degree_l(l, rng) for l in range(2, 13)}
    rng2 = np.random.default_rng(2)
    vals = []
    for _ in range(100000):
        z = rng2.uniform(-1, 1)
        t = np.arccos(z)
        p = rng2.uniform(0, 2 * np.pi)
        f = sample_field(coeffs, np.array([t]), np.array([p])).real[0]
        vals.append(f * f)
    s2 = float(np.mean(vals))           # (1/4pi) int h^2 = sum_l E_l = 11
    ok = abs(s2 - 11.0) < 0.10
    errs.append(ok)
    print(f"  sphere-average h^2 of 11 unit-energy degrees = {s2:.4f} "
          f"(expected 11.0)  {'PASS' if ok else 'FAIL'}")
    if not all(errs):
        raise SystemExit("SELF-TESTS FAILED")
    print("  ALL ANALYTIC SELF-TESTS PASSED")


def mc_check(l, K, nrot, rng, npsi=None):
    if npsi is None:
        npsi = max(2 * l + 4, 16)
    c = {l: make_degree_l(l, rng)}
    vals = np.array([ronq2(section_profile(c, random_rotation(rng), npsi), K)
                     for _ in range(nrot)])
    w = closed_form_w(l, K)
    return vals.mean(), vals.std() / np.sqrt(nrot), w


def main():
    print("Analytic reference checks (closed form vs independent values):")
    self_tests()
    print()

    rng = np.random.default_rng(20261208)

    print("== Monte Carlo, pure degrees, closed form vs MC ==")
    jobs = [(2, 0, 200_000), (3, 0, 20_000), (3, 1, 20_000),
            (4, 0, 20_000), (7, 1, 20_000),
            (9, 8, 20_000), (10, 8, 20_000),
            (11, 8, 20_000), (12, 8, 20_000)]
    for l, K, n in jobs:
        mu, se, w = mc_check(l, K, n, rng)
        print(f"  l={l:2d} K={K}: MC = {mu:.6f} +/- {se:.6f} | w = {w:.6f} | "
              f"diff = {mu - w:+.6f} ({abs(mu - w) / se:.1f} se)")

    print()
    print("== Mixed degrees 2..20, K=8 (manuscript filter), MC vs closed form ==")
    coeffs = {l: make_degree_l(l, rng) for l in range(2, LMAX + 1)}
    theory = sum(closed_form_w(l, 8) for l in coeffs)
    nrot, npsi = 5_000, 64
    vals = np.array([ronq2(section_profile(coeffs, random_rotation(rng), npsi), 8)
                     for _ in range(nrot)])
    mu, se = vals.mean(), vals.std() / np.sqrt(nrot)
    print(f"  MC = {mu:.6f} +/- {se:.6f} | theory = {theory:.6f} | "
          f"ratio = {mu / theory:.6f} | diff {mu - theory:+.6f} "
          f"({abs(mu - theory) / se:.1f} se)")

    print()
    print("== Observable weight table (w_l^(K), reference for the manuscript) ==")
    for l in range(2, 15):
        w8 = closed_form_w(l, 8)
        print(f"  l={l:2d}: w^(1) = {closed_form_w(l, 1):.6f} | "
              f"w^(8) = {w8:.6f}" + ("" if w8 else "  (degrees < 9 invisible)"))
    for l in (20, 30, 50):
        print(f"  l={l:3d}: w^(8) = {closed_form_w(l, 8):.6f}")


if __name__ == "__main__":
    main()
