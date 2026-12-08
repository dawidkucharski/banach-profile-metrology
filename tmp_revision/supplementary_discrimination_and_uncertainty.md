# Supplementary: discrimination-capability sensitivity (mean Ra)

Recomputed from the full 8-session sensitivity suite
(`tmp_revision/review_part_c.json`, `smoothing_strong.json`). Every
configuration keeps eight sessions (four per ball), so the two-sample
statistics use $\nu = 6$ and equal per-ball counts throughout.

| Configuration | ΔRa (nm) | σ₁ (nm) | σ₂ (nm) | σ_sess (nm) | 95 % CI of ΔRa (nm) | p (ν=6) | D₈₀, n=4 (nm) | D₈₀, n=5 (nm) |
|---|---|---|---|---|---|---|---|---|
| baseline (auto h8, close, s=0.01Nσ²) | 8.8 | 7.0 | 3.2 | 5.5 | (−0.6, 18.3) | 0.062 | 13.0 | 11.0 |
| threshold 30 | 17.4 | 12.5 | 2.6 | 9.0 | (1.8, 33.0) | 0.034 | 21.5 | 18.3 |
| threshold 90 | 6.8 | 7.5 | 4.1 | 6.1 | (−3.7, 17.3) | 0.163 | 14.4 | 12.3 |
| harmonics 1–4 | 12.2 | 11.6 | 3.4 | 8.6 | (−2.6, 27.1) | 0.090 | 20.4 | 17.3 |
| harmonics 1–10 | 9.4 | 6.9 | 2.9 | 5.3 | (0.2, 18.6) | 0.046 | 12.6 | 10.7 |
| closure off | 7.0 | 8.3 | 8.2 | 8.3 | (−7.3, 21.3) | 0.275 | 19.7 | 16.8 |
| smoothing ×10 | 7.8 | 3.6 | 4.3 | 4.0 | (1.0, 14.7) | 0.032 | 9.4 | 8.0 |

Interpretation:
- The between-ball difference varies 6.8–17.4 nm and D₈₀(n=5) 8.0–18.3 nm
  across scientifically reasonable configurations; the baseline 11 nm is
  protocol-specific. Changing the harmonic order changes the measurand
  definition, so those columns are sensitivity of the estimate, not
  measurement uncertainty of a fixed measurand.
- The difference is positive (ball 1 > ball 2) in every configuration and
  all configurations keep eight sessions (four per ball). Three of the
  seven configurations reach $p<0.05$ (threshold 30, harmonics 1–10,
  smoothing ×10); the baseline does not. No configuration was tuned for
  statistical significance; the baseline (threshold 60, orders 1–8,
  closure, s = 0.01·N·σ²) was fixed before the between-ball analysis and
  is documented in the manuscript. Processing-sensitivity ranges and
  variance-derived confidence limits are distinct effects.

## B3 investigation (session 3 of ball 2)

- Per-revolution Ra (0.5° bins): rev 2 = 135.9, rev 3 = 178.3,
  rev 4 = 132.1, rev 5 = 427.9, rev 6 = 72.9 nm.
- Descriptor of the revolution-averaged profile: Ra = 23.1 nm vs
  mean of per-revolution descriptors = 189.4 nm → cancellation ratio 0.12.
- Leave-one-out jackknife of mean Ra: [44.0, 50.9, 42.7, 106.6, 31.9] nm →
  u_A = 52.8 nm; removing rev 5 raises the reported mean from 23 to 107 nm.
- Registration: rev 5 is anti-correlated with revs 2, 3, 4
  (r = −0.91, −0.72, −0.95) and becomes positively correlated after a
  180° angular shift (r = +0.92, +0.72, +0.95). However, the
  registration diagnostic (`tmp_revision/b3_phase_diagnostic.txt`) does
  not support a clean half-turn shift: the best circular shifts differ
  across reference revolutions (approx. −147°, +160°, +176°, +112°),
  and the complex phase differences between the outlier and each
  reference do not follow the law $c'_k = c_k e^{ik\delta}$ with a
  single $\delta$ (residual phases vs $\pi$ scatter over orders 9–20).
  The 180° reversal is therefore consistent with dominant odd-order
  content or a coarse angular misregistration rather than a uniquely
  established physical half-turn slip; the original revolution is
  retained in all reported results, and a registration-adjusted
  comparison is reported as a diagnostic only.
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

| Session | u_A (nm) | u_B (nm) | u_c (nm) | U_{k=2} (nm) |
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

# Supplementary: equatorial spectral energy vs spherical spectrum (Eq. (1))

## Conventions

Real radial deviation expanded in orthonormal spherical harmonics
($\int |Y_{\ell m}|^2\,\mathrm{d}\Omega = 1$):

$$h(\theta,\phi) = \sum_{\ell=2}^{\infty}\sum_{m=-\ell}^{\ell}
a_{\ell m}Y_{\ell m}(\theta,\phi), \qquad
E_\ell = \frac{1}{4\pi}\sum_m |a_{\ell m}|^2,$$

so the squared RMS spherical deviation is $\sum_\ell E_\ell$. A great
circle at orientation $R$ (uniform on SO(3), sampled as random unit
quaternions) restricts $h$ to a circular profile whose Fourier
coefficients of order $k$ are linear combinations of the $a_{\ell m}$
with coefficients $\propto D^{(\ell)}_{km}(R)\,N_{\ell k}P_\ell^{|k|}(0)$.
Averaging $|c_k|^2$ over $R$ via
$\mathbb{E}_R[D^{(\ell)}_{km}D^{(\ell')*}_{k'm'}] =
\delta_{\ell\ell'}\delta_{kk'}\delta_{mm'}/(2\ell+1)$, applying
Parseval on the circle for a real profile
($\mathrm{RONq}^2_K = \sum_{|k|>K}|c_k|^2 = 2\sum_{k>K}|c_k|^2$), and
using $N_{\ell k}^2 = \frac{2\ell+1}{4\pi}\frac{(\ell-k)!}{(\ell+k)!}$
gives

$$\mathbb{E}_R[\mathrm{RONq}^2_K] = \sum_{\ell} w^{(K)}_\ell E_\ell,
\qquad w^{(K)}_\ell = 2\sum_{k=K+1}^{\ell}
\frac{(\ell-k)!}{(\ell+k)!}\,[P_\ell^k(0)]^2,$$

with $P_\ell^k(0)=0$ for odd $\ell-k$; the factor 2 accounts for the
$\pm k$ circular orders of a real profile.

## Independent analytic reference values (reviewer-provided, reproduced)

| weight | value | | weight | value |
|---|---|---|---|---|
| $w_2^{(0)}$ | 0.75 | | $w_9^{(8)}$ | 0.370941 |
| $w_3^{(0)}$ | 1.0 | | $w_{10}^{(8)}$ | 0.352394 |
| $w_3^{(1)}$ | 0.625 | | $w_{11}^{(8)}$ | 0.512573 |
| $w_4^{(0)}$ | 0.859375 | | $w_{12}^{(8)}$ | 0.490549 |
| $w_7^{(1)}$ | 0.829102 | | | |

All reproduced to at least the quoted precision by the closed form
(`tmp_revision/sh_equator_theory.py`, automated self-tests).

## Monte Carlo verification (`tmp_revision/sh_equator_theory_verification.txt`)

Sampling is exact: a degree-$\ell$ field on a great circle is a
trigonometric polynomial of degree $\ell$, so a DFT on $N\ge2\ell+1$
equispaced points recovers the circular coefficients without aliasing.

- Pure degree 2, $K=0$: MC (200 000 orientations) $= 0.7494 \pm 0.0011$
  vs closed form 0.75 (independent reviewer MC: 0.7497).
- Pure degrees $\ell=3,4,7$ ($K=0$ or $1$) and $\ell=9\dots12$ ($K=8$):
  all within $0.7$ MC standard errors of the closed form.
- Mixed field, degrees 2–20, $K=8$ (the manuscript filter): MC/closed-form
  ratio 1.0045, difference $1.3$ MC standard errors.

## Consequences used in the manuscript

- With circular orders 1–8 removed ($K=8$), $w_\ell=0$ for $\ell<9$:
  spherical degrees 2–8 are unobservable in the ideal model. For
  $\ell\ge9$ the weight rises with degree ($w_9=0.371$, $w_{10}=0.352$,
  $w_{11}=0.513$, $\dots$; 0.711 at $\ell=20$, 0.886 at $\ell=50$),
  approaching unity, so only the lowest visible degrees are strongly
  suppressed.
- The identity holds for uniformly distributed orientations; the
  campaign's few operator-chosen equators do not establish this
  distribution. The relation describes an idealised great-circle
  measurement operator: the transfer characteristics of the complete
  experimental chain (closure correction, sweep selection, binning,
  revolution averaging, adaptive spline smoothing) are not captured by
  the closed form, and no three-dimensional spherical-form estimates are
  inferred from the present residual profiles.
- Circular-level pipeline checks (review part B): a 100 nm synthetic
  sinusoid injected at circular order 12 survives the full chain,
  whereas the same amplitude at order 6 is removed by the harmonic
  filter, consistent with the intended pass-band; this validates the
  filter at circular-order level only, not the three-dimensional
  observability weights.
