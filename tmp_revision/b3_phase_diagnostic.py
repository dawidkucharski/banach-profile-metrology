"""B3 registration diagnostic: complex Fourier phase differences across orders.

Tests the hypothesis c'_k = c_k e^{ik delta} for the B3 outlier revolution
against the other four retained revolutions.  For delta = pi (half-turn):
even orders preserve phase, odd orders reverse sign.  Also performs a
registration-adjusted mean-profile comparison (reported as a sensitivity
only; the manuscript uses the original, unshifted revolution).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent.parent
RES = PROJECT / "results" / "bearing_ball_profile_analysis"
OUT = PROJECT / "tmp_revision"

BIN_DEG = 0.5
KMAX = 20          # orders 9..20 tested (orders 1..8 removed by the filter)
KMIN = 9


def binned_profile(table: pd.DataFrame, sweep: int, col: str):
    g = table[table.sweep_index == sweep]
    edges = np.arange(0.0, 360.0 + BIN_DEG, BIN_DEG)
    idx = np.digitize(g["angle_deg"], edges) - 1
    vals = g.groupby(idx)[col].mean()
    prof = np.full(len(edges) - 1, np.nan)
    prof[vals.index] = vals.values
    ok = np.isfinite(prof)
    if not np.all(ok):  # interpolate missing bins (rare)
        x = np.arange(len(prof))
        prof = np.interp(x, x[ok], prof[ok])
    return prof - prof.mean()


def fft_coeffs(prof: np.ndarray):
    X = np.fft.rfft(prof) / len(prof)
    return X


def circ_corr(a, b):
    """Circular cross-correlation r(delta) over shifts in degrees."""
    N = len(a)
    A, B = np.fft.rfft(a), np.fft.rfft(b)
    corr = np.fft.irfft(A * np.conj(B), n=N)
    denom = np.sqrt(np.sum(a * a) * np.sum(b * b))
    return np.roll(corr, N // 2) / denom  # index N//2+d maps to shift d bins


def main():
    table = pd.read_csv(RES / "bearing_ball_2_waxed7_s3_auto_h8_close"
                        / "profile_analysis.csv")
    sweeps = sorted(table["sweep_index"].unique())
    profs = {s: binned_profile(table, s, "smoothed_profile_nm") for s in sweeps}
    # detrended (unsmoothed) residual for the wide-band phase test
    profs_dt = {s: binned_profile(table, s, "detrended_residual_nm") for s in sweeps}
    lines: list[str] = []
    lines.append(f"B3 sweeps: {sweeps} (720 bins of {BIN_DEG} deg, "
                 f"smoothed spline profiles)")

    # --- pairwise correlation, identify outlier ---
    lines.append("\n== Pairwise correlations (smoothed profiles, binned) ==")
    for i, s1 in enumerate(sweeps):
        for s2 in sweeps[i + 1:]:
            r = np.corrcoef(profs[s1], profs[s2])[0, 1]
            lines.append(f"  rev {s1} vs rev {s2}: r = {r:+.3f}")
    rs = {s: float(np.mean([np.corrcoef(profs[s], profs[t])[0, 1]
                            for t in sweeps if t != s])) for s in sweeps}
    outlier = min(rs, key=rs.get)
    lines.append(f"  mean r vs others: { {s: round(v, 3) for s, v in rs.items()} }")
    lines.append(f"  outlier candidate: revolution {outlier}")

    refs = [s for s in sweeps if s != outlier]
    lines.append("\n== Circular cross-correlation, outlier vs each other rev ==")
    N = len(profs[outlier])
    deg_per_bin = 360.0 / N
    for s in refs:
        corr = circ_corr(profs[outlier], profs[s])
        shift_idx = int(np.argmax(corr))
        r0 = corr[N // 2]
        rmax = corr[shift_idx]
        delta = (shift_idx - N // 2) * deg_per_bin
        if delta > 180:
            delta -= 360
        r180 = corr[(N // 2 + int(round(180.0 / deg_per_bin))) % N]
        lines.append(f"  vs rev {s}: r(0) = {r0:+.3f} | r(180) = {r180:+.3f} | "
                     f"r_max = {rmax:+.3f} at delta = {delta:+.1f} deg")

    # --- complex Fourier phase test ---
    lines.append("\n== Complex phase differences across orders (k = 9..20) ==")
    Xo = fft_coeffs(profs[outlier])
    for s in refs:
        Xr = fft_coeffs(profs[s])
        per_k = []
        for k in range(KMIN, KMAX + 1):
            if k >= len(Xo):
                break
            w = abs(Xo[k] * Xr[k])
            if w < 1e-12:
                continue
            # delta_k = arg(Xo/Xr)/k  ->  phase difference per order
            d = np.angle(Xo[k] * np.conj(Xr[k])) / k
            per_k.append((k, d, w))
        if not per_k:
            continue
        ks, ds, ws = np.array(per_k).T
        # circular mean of k*delta (= phase difference)
        ph = np.angle(np.sum(ws * np.exp(1j * ks * ds)))
        delta_est = np.degrees(ph)
        # test the pi hypothesis: residual phase after removing k*pi
        res = np.angle(np.sum(ws * np.exp(1j * (ks * ds - ks * np.pi))))
        lines.append(f"  vs rev {s}: delta_est = {delta_est:+.1f} deg "
                     f"(circular mean over k); residual phase vs pi = "
                     f"{np.degrees(res):+.1f} deg")
        # even/odd check at delta = pi
        for k in range(KMIN, KMAX + 1):
            if k >= len(Xo) or abs(Xo[k] * Xr[k]) < 1e-12:
                continue
            e = np.angle(Xo[k] * np.conj(Xr[k]) * (-1.0) ** k)
            if abs(e) < 0.35 or abs(abs(e) - np.pi) < 0.35:
                pass
        # explicit even/odd amplitude ratios after pi alignment
        ev, od = [], []
        for k in range(KMIN, KMAX + 1):
            if k >= len(Xo) or abs(Xr[k]) < 1e-12:
                continue
            ratio = Xo[k] / (Xr[k] * (-1.0) ** k)
            (ev if k % 2 == 0 else od).append((k, abs(ratio), np.angle(ratio)))
        for name, lst in (("even", ev), ("odd", od)):
            if lst:
                ks = [t[0] for t in lst]
                mags = [t[1] for t in lst]
                angs = [t[2] for t in lst]
                lines.append(f"    {name} k = {ks}: |ratio| = "
                             f"{[round(m, 2) for m in mags]}, "
                             f"arg = {[round(np.degrees(a)) for a in angs]} deg")

    # --- phase test repeated on unsmoothed (detrended) residuals ---
    lines.append("\n== Same phase test on unsmoothed detrended residuals ==")
    Xo_dt = fft_coeffs(profs_dt[outlier])
    for s in refs:
        Xr_dt = fft_coeffs(profs_dt[s])
        per_k = []
        for k in range(KMIN, KMAX + 1):
            if k >= len(Xo_dt):
                break
            w = abs(Xo_dt[k] * Xr_dt[k])
            if w < 1e-12:
                continue
            d = np.angle(Xo_dt[k] * np.conj(Xr_dt[k])) / k
            per_k.append((k, d, w))
        if not per_k:
            continue
        ks, ds, ws = np.array(per_k).T
        ph = np.angle(np.sum(ws * np.exp(1j * ks * ds)))
        delta_est = np.degrees(ph)
        res = np.angle(np.sum(ws * np.exp(1j * (ks * ds - ks * np.pi))))
        lines.append(f"  vs rev {s}: delta_est = {delta_est:+.1f} deg; "
                     f"residual phase vs pi = {np.degrees(res):+.1f} deg")

    # --- registration-adjusted comparison (sensitivity only) ---
    lines.append("\n== Registration-adjusted mean profile (sensitivity only) ==")    # best shift from outlier vs the mean of the other four
    mean_others = np.mean([profs[s] for s in refs], axis=0)
    corr = circ_corr(profs[outlier], mean_others)
    best = int(np.argmax(corr)) - N // 2
    delta_best = best * deg_per_bin
    kk = np.fft.rfftfreq(N, d=1.0) * 2 * np.pi  # rad per bin
    X = np.fft.rfft(profs[outlier])
    shifted = np.fft.irfft(X * np.exp(-1j * kk * best), n=N)

    def ra(p):
        return float(np.mean(np.abs(p)))

    def ronq(p):
        return float(np.sqrt(np.mean(p * p)))

    def ront(p):
        return float(np.max(p) - np.min(p))

    mean_orig = np.mean([profs[s] for s in sweeps], axis=0)
    mean_adj = np.mean([profs[s] for s in refs] + [shifted], axis=0)
    lines.append(f"  best shift of rev {outlier}: {delta_best:+.1f} deg")
    for name, m in (("original", mean_orig), ("adjusted", mean_adj)):
        lines.append(f"  mean profile ({name}): Ra = {ra(m):.1f} nm | "
                     f"RONq = {ronq(m):.1f} nm | RONt = {ront(m):.1f} nm")
    lines.append("  (manuscript uses the ORIGINAL revolution; adjusted values "
                 "are a diagnostic, not a correction)")

    report = "\n".join(lines)
    print(report)
    (OUT / "b3_phase_diagnostic.txt").write_text(report + "\n")


if __name__ == "__main__":
    main()
