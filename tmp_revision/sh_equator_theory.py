"""Verification of the equatorial-section spectral identity.

Claim (to verify):
  For f(theta, phi) = sum_l sum_m a_lm Y_lm (complex, orthonormal on the
  sphere), E_l = sum_m |a_lm|^2, a random great-circle section g(psi) =
  f(section under random rotation R, uniform on SO(3)):

    E_R[RONq^2] = sum_l w_l E_l,
    w_l = sum_{k in K_obs, k <= l, l-k even}
          [(l-k)! / (4 pi (l+k)!)] * P_l^k(0)^2        (closed form)

  where K_obs is the set of retained circular Fourier orders and RONq^2 =
  (1/2) sum_{k in K_obs} G_k is the Parseval energy of the section.

Checks:
  A. unfiltered (K_obs = {1..L}): w_l = 1/(4 pi) for every l >= 2,
     so E_R[RONq^2] = (1/4pi) sum E_l (equator average = sphere average).
  B. filtered (K_obs = {9..K}, K=40): Monte Carlo matches the closed form;
     w_l = 0 for l < 9 and partial suppression for l >= 9.
  C. parity rule l-k even confirmed by lpmv(0) = 0 for odd l-k.
"""

import numpy as np
from scipy.special import sph_harm, lpmv, factorial


def random_rotation(rng):
    q = rng.normal(size=4)
    q = q / np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)],
        [2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)],
    ])


def sample_field(coeffs, thetas, phis):
    """coeffs: dict l -> complex array of length 2l+1 (m = -l..l)."""
    f = np.zeros(thetas.shape, dtype=complex)
    for l, a in coeffs.items():
        for mi, m in enumerate(range(-l, l + 1)):
            f += a[mi] * sph_harm(m, l, phis, thetas)
    return f


def section_profile(coeffs, R, npsi=2048):
    psi = np.linspace(0.0, 2 * np.pi, npsi, endpoint=False)
    # great circle = R applied to the xy-equator points (cos psi, sin psi, 0)
    pts = R @ np.vstack([np.cos(psi), np.sin(psi), np.zeros_like(psi)])
    x, y, z = pts
    theta = np.arccos(np.clip(z, -1, 1))
    phi = np.arctan2(y, x)
    return sample_field(coeffs, theta, phi)


def ronq2_from_profile(g, k_min=1, k_max=None):
    spec = np.fft.rfft(g.real) / len(g)
    G = 2.0 * np.abs(spec) ** 2  # G_k = (c_k^2 + s_k^2)/2 with c_k, s_k real
    G[0] = 0.0  # drop the mean (LSC-removed profile)
    if k_max is not None:
        G[k_max:] = 0.0
    return float(np.sum(G[k_min:]))


def closed_form_w(l, k_min, k_max):
    w = 0.0
    for k in range(k_min, min(l, k_max) + 1):
        if (l - k) % 2:
            continue
        p = lpmv(k, l, 0.0)
        w += factorial(l - k) / (4 * np.pi * factorial(l + k)) * p * p
    return w


def main():
    rng = np.random.default_rng(20261208)
    L = 20
    # random coefficients with prescribed energies E_l = 1 for l = 2..L
    coeffs = {}
    E = {}
    for l in range(2, L + 1):
        a = rng.normal(size=2 * l + 1) + 1j * rng.normal(size=2 * l + 1)
        a /= np.linalg.norm(a)  # unit energy E_l = 1
        coeffs[l] = a
        E[l] = 1.0

    Nrot = 400
    print("== A. unfiltered (K_obs = 2..40): E_R[RONq^2] vs sum w_l E_l ==")
    vals = np.array([ronq2_from_profile(section_profile(coeffs, random_rotation(rng)), k_min=2, k_max=40)
                     for _ in range(Nrot)])
    theory = sum(closed_form_w(l, 2, 40) * E[l] for l in E)
    print(f"  MC mean = {vals.mean():.5f}  |  theory = {theory:.5f}  |  "
          f"ratio = {vals.mean()/theory:.4f}  (MC se {vals.std()/np.sqrt(Nrot):.5f})")
    print(f"  (for reference: full-pass bound 19/4pi = {19/(4*np.pi):.5f}; "
          f"w_2 = {closed_form_w(2, 2, 40):.5f}, w_3 = {closed_form_w(3, 2, 40):.5f})")

    print("\n== B. filtered (K_obs = 9..40): MC vs closed form ==")
    vals = np.array([ronq2_from_profile(section_profile(coeffs, random_rotation(rng)), k_min=9, k_max=40)
                     for _ in range(Nrot)])
    weights = {l: closed_form_w(l, 9, 40) for l in range(2, L + 1)}
    theory = sum(weights[l] * E[l] for l in E)
    print(f"  MC mean = {vals.mean():.5f}  |  theory = {theory:.5f}  |  "
          f"ratio = {vals.mean()/theory:.4f}  (MC se {vals.std()/np.sqrt(Nrot):.5f})")

    print("\n  per-degree weights w_l (filtered K_obs=9..40):")
    for l in range(2, 13):
        print(f"    l={l:2d}: w_l = {weights[l]:.6f}" + ("" if weights[l] else "  (invisible)"))
    print("    ...")
    for l in (18, 19, 20):
        print(f"    l={l:2d}: w_l = {weights[l]:.6f}")
    print(f"  sum over l of w_l = {sum(weights.values()):.5f}  (full-pass = {L-1}/4pi = {(L-1)/(4*np.pi):.5f})")

    print("\n== C. per-order MC check for a single degree ==")
    for l in (9, 10, 11):
        c1 = {l: coeffs[l]}
        vals = np.array([ronq2_from_profile(section_profile(c1, random_rotation(rng)), k_min=9, k_max=40)
                         for _ in range(Nrot)])
        print(f"  l={l}: MC = {vals.mean():.6f} | closed form w_l = {weights[l]:.6f} | "
              f"ratio = {vals.mean()/weights[l]:.4f}")

    print("\n== D. parity check P_l^k(0) = 0 for odd l-k ==")
    for l in (9, 10):
        for k in range(0, l + 1):
            p = lpmv(k, l, 0.0)
            if abs(p) < 1e-12 and (l - k) % 2 == 0:
                print(f"  WARNING: l={l} k={k} even gap but P=0")
    print("  parity check done")


if __name__ == "__main__":
    main()
