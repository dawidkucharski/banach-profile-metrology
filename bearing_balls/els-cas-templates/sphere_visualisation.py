"""Spherical shape visualisation consistent with the measured equators.

1. Per-ball degree energies E_l = C l^-2.5 calibrated to the measured
   observable content S2_hat (ball 1: 1784 nm^2, ball 2: 739 nm^2).
2. Real-form realisations (Gaussian coefficients, fixed seeds) evaluated
   on a lat-lon grid -> feasible spherical deviation maps per ball.
3. Degree-spectrum recovery from N random equators (unknown orientations):
   per-order energies e_k observed, E_l recovered by non-negative least
   squares on the kernel K[k,l]; truth vs recovered for N = 8, 32, 128.
4. Map generated from the recovered spectrum for comparison.

Outputs: sphere_visualisation.json / .txt, fig_sphere_maps.pdf,
fig_spectrum_recovery.pdf
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy import special

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
})

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261212)
L_MIN, L_MAX, K_MIN = 9, 40, 9
P = 2.0   # degree-spectrum slope validated against the measured equators
NTH, NPHI = 180, 360
TH = np.linspace(0.0, np.pi, NTH)
PH = np.linspace(0.0, 2 * np.pi, NPHI, endpoint=False)
TT, PP = np.meshgrid(TH, PH, indexing="ij")


def kernel() -> np.ndarray:
    n = L_MAX - K_MIN + 1
    K = np.zeros((n, n))
    for i, k in enumerate(range(K_MIN, L_MAX + 1)):
        for j, l in enumerate(range(K_MIN + i, L_MAX + 1), start=i):
            K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                       * float(special.lpmv(k, l, 0.0)) ** 2)
    return K


def degree_energies(s2: float, K: np.ndarray) -> dict:
    ls = np.arange(L_MIN, L_MAX + 1)
    C = s2 / sum(2 * K[:, j].sum() * l ** (-P) for j, l in enumerate(ls))
    return {int(l): C * l ** (-P) for l in ls}


def realisation(E: dict, seed: int) -> np.ndarray:
    """One Gaussian real-form realisation on the grid (nm)."""
    rng = np.random.default_rng(seed)
    h = np.zeros((NTH, NPHI), dtype=complex)
    for l, El in E.items():
        var = 4 * np.pi * El / (2 * l + 1)
        a0 = rng.normal(0.0, math.sqrt(var))
        h += a0 * special.sph_harm(0, l, PP, TT)
        for m in range(1, l + 1):
            a = (rng.normal(0.0, math.sqrt(var / 2))
                 + 1j * rng.normal(0.0, math.sqrt(var / 2)))
            y = special.sph_harm(m, l, PP, TT)
            h += a * y + np.conj(a) * np.conj(y)
    return h.real


def recover_spectrum(E_true: dict, N: int, K: np.ndarray) -> np.ndarray:
    ls = np.arange(L_MIN, L_MAX + 1)
    Et = np.array([E_true[int(l)] for l in ls])
    sig2 = Et @ K.T
    c = (RNG.standard_normal((N, len(ls))) + 1j * RNG.standard_normal((N, len(ls))))
    c *= np.sqrt(sig2[None, :] / 2.0)
    e_obs = (2 * np.abs(c) ** 2).mean(axis=0) / 2.0   # e_k = sigma_k^2
    # Tikhonov: smoothness prior on the degree spectrum
    D2 = (np.diag(np.full(len(ls), 2.0))
          - np.diag(np.ones(len(ls) - 1), 1)
          - np.diag(np.ones(len(ls) - 1), -1))
    lam = 1e-3
    A = K.T @ K + lam * (D2 @ D2)
    b = K.T @ e_obs
    return np.maximum(np.linalg.solve(A, b), 0.0)


def area_rms(h: np.ndarray) -> float:
    w = np.sin(TT)
    return float(np.sqrt(np.sum(h ** 2 * w) / np.sum(w)))


def main() -> None:
    K = kernel()
    res, lines = {}, ["== SPHERE VISUALISATION =="]
    ls = np.arange(L_MIN, L_MAX + 1)

    # feasible maps per ball
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.4))
    for ax, (name, s2, seed) in zip(axes, [("ball 1", 1784.0, 101),
                                            ("ball 2", 739.0, 202)]):
        E = degree_energies(s2, K)
        h = realisation(E, seed)
        rms = area_rms(h)
        vmax = float(np.percentile(np.abs(h), 99.5))
        im = ax.pcolormesh(np.rad2deg(PH), np.rad2deg(TH), h,
                           cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                           shading="auto")
        ax.set_xlabel("longitude (deg)")
        ax.set_ylabel("colatitude (deg)")
        ax.set_title(f"{name}: RMS {rms:.0f} nm (degrees 9\u201340)")
        fig.colorbar(im, ax=ax, label="deviation (nm)", shrink=0.85)
        res[name] = {"seed": seed, "RMS_nm": round(rms, 1),
                     "S2_nm2": s2, "p": P}
        lines.append(f"  {name}: realisation RMS={rms:.1f} nm "
                     f"(seeded {seed}, p={P})")
    fig.tight_layout()
    fig.savefig(OUT / "fig_sphere_maps.pdf")
    plt.close(fig)

    # spectrum recovery for both balls
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.0), sharey=True)
    res["recovery"] = {}
    for ax, (name, s2) in zip(axes, [("ball 1", 1784.0), ("ball 2", 739.0)]):
        E_true = degree_energies(s2, K)
        ax.plot(ls, [E_true[int(l)] for l in ls], "k-", lw=1.2,
                label="truth")
        rec = {}
        for N, style in [(8, "s"), (32, "^"), (128, "o")]:
            E_rec = recover_spectrum(E_true, N, K)
            err = float(np.linalg.norm(E_rec - np.array([E_true[int(l)]
                                                        for l in ls]))
                        / np.linalg.norm([E_true[int(l)] for l in ls]))
            ax.plot(ls, E_rec, style, ms=4, label=f"N={N} ({err:.0%})")
            rec[str(N)] = {"rel_err": round(err, 3),
                           "E_rec": [round(float(v), 1) for v in E_rec]}
            lines.append(f"  recovery {name} N={N}: relative RMS error "
                         f"{err:.2%}")
        ax.set_yscale("log")
        ax.set_xlabel("degree $\\ell$")
        ax.set_title(name)
        ax.grid(alpha=0.3, lw=0.4, which="both")
        res["recovery"][name] = rec
    axes[0].set_ylabel("degree energy $E_\\ell$ (nm$^2$)")
    axes[1].legend(frameon=True, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_spectrum_recovery.pdf")
    plt.close(fig)

    # map from the recovered spectrum (N=128)
    # map from the recovered spectrum (N=128, ball 1)
    E_true = degree_energies(1784.0, K)
    E_rec128 = {int(l): v for l, v in zip(ls, recover_spectrum(E_true, 128, K))}
    h_rec = realisation(E_rec128, 303)
    res["recovered_map_rms_nm"] = round(area_rms(h_rec), 1)
    lines.append(f"  map from recovered spectrum (N=128, ball 1): "
                 f"RMS={res['recovered_map_rms_nm']:.1f} nm "
                 f"(truth {area_rms(realisation(E_true, 101)):.1f})")

    # coverage validation of the model against the measured equators
    spec = json.loads((OUT / "spectral_orders.json").read_text())
    nk = len(ls)
    res["coverage"] = {}
    for b, labs, s2 in [(1, ["A2", "A3", "A4", "A5"], 1784.0),
                        (2, ["B1", "B2", "B3", "B4"], 739.0)]:
        w = 2 * K.sum(axis=0)
        Et = degree_energies(s2, K)
        Et_arr = np.array([Et[int(l)] for l in ls])
        sig2 = Et_arr @ K.T
        c = (RNG.standard_normal((20000, nk))
             + 1j * RNG.standard_normal((20000, nk)))
        c *= np.sqrt(sig2[None, :] / 2.0)
        E = 2 * np.abs(c) ** 2
        lo = np.percentile(E, 5, axis=0)
        hi = np.percentile(E, 95, axis=0)
        real = np.array([[spec[l]["coherent_amp_nm"][k - 2] ** 2 / 2
                          for k in ls] for l in labs])
        cov = float(np.mean((real >= lo) & (real <= hi)))
        res["coverage"][f"ball {b}"] = round(cov, 3)
        lines.append(f"  coverage ball {b}: {cov:.2f} of real per-order "
                     f"energies inside the model 90% intervals (p={P})")
    (OUT / "map_validation.json").write_text(
        json.dumps(res["coverage"], indent=2))

    # 3D rotating views (for further usage, not in the manuscript)
    views = OUT / "3d_views"
    views.mkdir(exist_ok=True)
    from matplotlib import cm
    from matplotlib.colors import Normalize
    for name, s2, seed in [("ball 1", 1784.0, 101), ("ball 2", 739.0, 202)]:
        E = degree_energies(s2, K)
        h = realisation(E, seed)
        vmax = float(np.percentile(np.abs(h), 99.5))
        scale = 0.25 / max(vmax, 1e-9)       # display exaggeration (1/R)
        R_MM = 15.0
        X = (R_MM + R_MM * scale * h) * np.sin(TT) * np.cos(PP)
        Y = (R_MM + R_MM * scale * h) * np.sin(TT) * np.sin(PP)
        Z = (R_MM + R_MM * scale * h) * np.cos(TT)
        exaggeration = R_MM * scale / 1.0 * 1e6   # mm per nm -> x
        fig3 = plt.figure(figsize=(4.6, 4.6))
        ax3 = fig3.add_subplot(111, projection="3d")
        norm = Normalize(vmin=-vmax, vmax=vmax)
        surf = ax3.plot_surface(X, Y, Z, rstride=2, cstride=2,
                                facecolors=cm.RdBu_r(norm(h)),
                                linewidth=0, antialiased=False)
        ax3.set_box_aspect((1, 1, 1))
        ax3.set_xlim(-R_MM, R_MM)
        ax3.set_ylim(-R_MM, R_MM)
        ax3.set_zlim(-R_MM, R_MM)
        ax3.set_xticks([-15, 0, 15])
        ax3.set_yticks([-15, 0, 15])
        ax3.set_zticks([-15, 0, 15])
        ax3.tick_params(axis="both", labelsize=8, pad=-2)
        # keep the sphere fully visible: no clipping, transparent panes,
        # no grid, no axis lines crossing the surface
        ax3.set_xlim(-19, 19)
        ax3.set_ylim(-19, 19)
        ax3.set_zlim(-19, 19)
        ax3.grid(False)
        for axis in (ax3.xaxis, ax3.yaxis, ax3.zaxis):
            axis.set_pane_color((1.0, 1.0, 1.0, 0.0))
            axis.line.set_color("#8a8a8a")
            axis.line.set_visible(True)
        ax3.set_xlabel("x (mm)", labelpad=6)
        ax3.set_ylabel("y (mm)", labelpad=6)
        ax3.set_zlabel("z (mm)", labelpad=6)
        ax3.set_title(f"{name}: deviations exaggerated "
                      f"$\\times${exaggeration / 1e3:.0f}k")
        mappable = cm.ScalarMappable(norm=norm, cmap="RdBu_r")
        fig3.colorbar(mappable, ax=ax3, label="deviation (nm)",
                      shrink=0.6, pad=0.08)
        ax3.view_init(elev=20.0, azim=0.0)
        # vector PDF stills at fixed azimuths (crisp under magnification)
        for az in (0, 90, 180, 270):
            ax3.view_init(elev=20.0, azim=float(az))
            fig3.savefig(
                views / f"{name.replace(' ', '')}_sphere_3d_az{az:03d}.pdf",
                format="pdf")
        ax3.view_init(elev=20.0, azim=0.0)
        frames = []
        for az in range(0, 360, 4):
            ax3.view_init(elev=20.0, azim=float(az))
            fig3.canvas.draw()
            frames.append(np.asarray(fig3.canvas.buffer_rgba()).copy())
        still = frames[0]
        from PIL import Image
        Image.fromarray(still).save(
            views / f"{name.replace(' ', '')}_sphere_3d.png")
        ims = [Image.fromarray(fr).resize((360, 360)) for fr in frames]
        ims[0].save(views / f"{name.replace(' ', '')}_sphere_rotating.gif",
                    save_all=True, append_images=ims[1:], duration=40,
                    loop=0)
        plt.close(fig3)
        lines.append(f"  3D rotating view saved for {name} "
                     f"({len(frames)} frames, R=15 mm, exaggeration "
                     f"{exaggeration/1e3:.0f}k)")

    (OUT / "sphere_visualisation.json").write_text(json.dumps(res, indent=2))
    (OUT / "sphere_visualisation.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
