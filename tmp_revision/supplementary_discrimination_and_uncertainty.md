# Supplementary: discrimination-capability sensitivity (mean Ra)

Recomputed from the full 8-session sensitivity suite
(`tmp_revision/review_part_c.json`, `smoothing_strong.json`). Every
configuration keeps eight sessions (four per ball), so the two-sample
statistics use $\nu = 6$ and equal per-ball counts throughout.

| Configuration | ΔRa (nm) | σ₁ (nm) | σ₂ (nm) | σ_sess (nm) | 95 % CI of ΔRa (nm) | D₈₀, n=4 (nm) | D₈₀, n=5 (nm) |
|---|---|---|---|---|---|---|---|
| baseline (auto h8, close, s=0.01Nσ²) | 8.8 | 7.0 | 3.2 | 5.5 | (−0.6, 18.3) | 13.0 | 11.0 |
| threshold 30 | 17.4 | 12.5 | 2.6 | 9.0 | (1.8, 33.0) | 21.5 | 18.3 |
| threshold 90 | 6.8 | 7.5 | 4.1 | 6.1 | (−3.7, 17.3) | 14.4 | 12.3 |
| harmonics 1–4 | 12.2 | 11.6 | 3.4 | 8.6 | (−2.6, 27.1) | 20.4 | 17.3 |
| harmonics 1–10 | 9.4 | 6.9 | 2.9 | 5.3 | (0.2, 18.6) | 12.6 | 10.7 |
| closure off | 7.0 | 8.3 | 8.2 | 8.3 | (−7.3, 21.3) | 19.7 | 16.8 |
| smoothing ×10 | 7.8 | 3.6 | 4.3 | 4.0 | (1.0, 14.7) | 9.4 | 8.0 |

Interpretation:
- The between-ball difference varies 6.8–17.4 nm and D₈₀(n=5) 8.0–18.3 nm
  across scientifically reasonable configurations; the baseline 11 nm is
  protocol-specific. Changing the harmonic order changes the measurand
  definition, so those columns are sensitivity of the estimate, not
  measurement uncertainty of a fixed measurand.
- No configuration was tuned for statistical significance; the baseline
  (threshold 60, orders 1–8, closure, s = 0.01·N·σ²) was fixed before the
  between-ball analysis and is documented in the manuscript.

## B3 investigation (session 3 of ball 2)

- Per-revolution Ra (0.5° bins): rev 2 = 135.9, rev 3 = 178.3,
  rev 4 = 132.1, rev 5 = 427.9, rev 6 = 72.9 nm.
- Descriptor of the revolution-averaged profile: Ra = 23.1 nm vs
  mean of per-revolution descriptors = 189.4 nm → cancellation ratio 0.12.
- Leave-one-out jackknife of mean Ra: [44.0, 50.9, 42.7, 106.6, 31.9] nm →
  u_A = 52.8 nm; removing rev 5 raises the reported mean from 23 to 107 nm.
- Registration: rev 5 is anti-correlated with revs 2, 3, 4
  (r = −0.91, −0.72, −0.95) and becomes positively correlated after a
  180° (360-bin) angular shift (r = +0.92, +0.72, +0.95), consistent with a
  half-turn slip of the ball within its mount; a processing registration
  artefact is not fully excluded.
- B3 fringe-displacement event counts per sweep: {0: 145, 1: 343, 2: 3,
  3: 5, 4: 4, 5: 47, 6: 22}; the auto rule (threshold 60) drops only
  sweeps 0 and 1, retaining rev 5.

## Uncertainty-model verification

- Type A (mean-profile): leave-one-out jackknife of the revolution-averaged
  profile (replicate verified for B3: u_A = 52.81 nm matches the stored
  budget). For the two-revolution session A2 the half-range heuristic is used
  (u_A = 11.11 nm). The jackknife standard error is a finite-variance
  estimate; the combined Monte Carlo treats it as a Gaussian contribution —
  no Student-t random variates with 1–2 degrees of freedom are drawn, so the
  infinite-variance issue does not arise.
- Constant angular offsets: verified negligible for full-period descriptors
  (u_B(mean Ra) = 0.001 nm from a 0.0003° global offset alone, 2000 trials).
- Coverage 90–96 % (mean 94 %) is computed on the combined
  Type A ⊕ Type B model distributions and is reported as model-based.
- Height-scale 5 % and closure drift 100 nm/rev remain modelling assumptions
  (see `unresolved_issues.md`).

## Session-level uncertainty budget (mean-profile Ra, M = 10 000)

| Session | u_A (nm) | u_B (nm) | u_c (nm) | U95 (nm) |
|---|---|---|---|---|
| A2 | 11.1 | 6.5 | 12.9 | 25.7 |
| A3 | 9.1 | 3.4 | 9.7 | 19.5 |
| A4 | 3.9 | 3.6 | 5.3 | 10.5 |
| A5 | 9.5 | 3.7 | 10.2 | 20.3 |
| B1 | 26.1 | 3.8 | 26.4 | 52.8 |
| B2 | 8.4 | 5.4 | 10.0 | 20.0 |
| B3 | 52.8 | 3.2 | 52.9 | 105.8 |
| B4 | 4.4 | 3.3 | 5.5 | 10.9 |

Full per-descriptor budgets (RONt, RONq, Ra, L∞) for all sessions are in
`tmp_revision/coverage_check.txt` and `results/bearing_ball_profile_analysis/
<session>/uncertainty_budget.json`.

---

# Supplementary: equatorial spectral energy vs spherical spectrum (Eq. (3))

## Derivation outline

1. Write the ball's radial deviation as a real spherical-harmonic expansion
   with degree-$\ell$ energy $E_\ell = \sum_m |a_{\ell m}|^2$ (spectral
   energy per degree).
2. A great-circle section at orientation $R$ (rotation applied to the field)
   has circular harmonic coefficients that are linear combinations of the
   $a_{\ell m}$ with coefficients proportional to associated Legendre
   functions $P_\ell^k$ evaluated at $0$; only orders with $\ell-k$ even
   survive on the equator (parity property $P_\ell^k(0)=0$ for odd
   $\ell-k$).
3. Averaging the squared circular coefficients over uniformly distributed
   rotations $R$ (uniform measure on SO(3), sampled as random unit
   quaternions) and applying Parseval on the circle gives

$$w_\ell = \frac{1}{4\pi}
\sum_{\substack{k\in\mathcal{K}\\ k\le\ell,\ \ell-k\ \mathrm{even}}}
\frac{(\ell-k)!}{(\ell+k)!}\,P_\ell^k(0)^2,$$

   with $\mathrm{RONq}^2 = \sum_{k\in\mathcal{K}} G_k$ where
   $G_k = (c_k^2+s_k^2)/2 = 2\,|\mathrm{rfft}/N|^2$ for the discrete profile.
4. Numerical verification (`tmp_revision/sh_equator_theory.py`,
   `tmp_revision/sh_equator_theory_verification.txt`):
   - unfiltered $\mathcal{K}=2\dots40$: MC/closed-form ratio 1.0250;
   - filtered $\mathcal{K}=9\dots40$: ratio 1.0255;
   - per-degree checks $\ell=9,10,11$: ratios 0.94–1.07 (MC se ≈ 0.005).

## Consequences used in the manuscript

- With circular orders 1–8 removed, $w_\ell = 0$ for $\ell < 9$; summing the
  weights $\ell = 9\dots20$ gives 0.279 against the full-pass value
  $19/4\pi \approx 1.512$ — about 18 % of the spectral energy remains
  observable at a fixed equatorial height.
- The identity holds for uniformly distributed orientations; the campaign's
  few operator-chosen equators do not establish this distribution, so the
  manuscript reports the relation only as the analytical bridge to the
  identifiability and inversion studies, with no spherical-form values
  inferred and no three-dimensional reconstruction claimed.
