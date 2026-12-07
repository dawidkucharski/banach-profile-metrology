# Numerical audit and sensitivity report — IMEKO 2027 extended abstract

Companion to `IMEKO_2027/banach_balls_imeko.tex` (revised version, 4 pages).
All numbers below were recomputed with `.venv/bin/python` (Python 3.9, macOS)
on the local Aurora workspace. Reproducing scripts: `scripts/recompute_bearing_ball_subset.py`,
`scripts/compute_descriptor_uncertainty.py`, `tmp_revision/review_part_b.py`
(deleted after run; source preserved in the session transcript), and
`tmp_revision/review_part_b.txt` (printed output).

## 1. Data set

- 8 independent measurement sessions: ball 1 sessions A2–A5, ball 2 sessions B1–B4.
- Recipe `auto_h8_close`: harmonics $n=2\dots8$, automatic jump-density sweep
  selection (threshold 60), 400°-overlap closure, spline dof 20.
- Session A1 (ball 1, s1) is excluded from every analysis: it was declared a
  commissioning session and its mean Ra is a statistical outlier (Grubbs
  $G=2.26$ against the ball-1 sessions).

## 2. Final descriptor values (mean-profile, nm)

| Session | kept revs | mean RONt | mean RONq | mean Ra | pooled RONt |
|---|---|---|---|---|---|
| A2 | 2 | 394 | 45 | 32 | 916 |
| A3 | 4 | 559 | 58 | 38 | 1040 |
| A4 | 4 | 161 | 29 | 24 | 424 |
| A5 | 4 | 233 | 31 | 23 | 814 |
| B1 | 4 | 269 | 30 | 22 | 829 |
| B2 | 3 | 135 | 21 | 16 | 512 |
| B3 | 5 | 245 | 32 | 23 | 1796 |
| B4 | 5 | 167 | 25 | 20 | 567 |

Source: `results/bearing_ball_profile_analysis/balls_summary.csv`,
variant `*_auto_h8_close`.

## 3. Statistics (mean Ra, 8 sessions)

- Ball 1: n = 4, mean = 29.25 nm, sd = 7.14 nm; ball 2: n = 4, mean = 20.25 nm, sd = 3.30 nm.
- Between-ball difference = 9.00 nm (paper: about 9 nm).
- Pooled between-session sd $\sigma_\text{sess}$ = 5.50 nm (paper: 5.5 nm).
- Student t-test: $t=2.289$, $p=0.0617$ (paper: $p=0.062$), $\nu=6$.
- Welch test: $p=0.0810$ (paper: 0.081).
- Exact permutation test (all $\binom{8}{4}=70$ splits): $p=0.0571$ (paper: 0.057).
- 95% CI of the difference: (−0.59, 18.28) nm (paper: −0.6 to 18 nm).
- 95% CI of $\sigma_\text{sess}$ (chi-squared, $\nu=6$): (3.51, 12.01) nm (paper: 3.5 to 12 nm).

## 4. Power / minimum detectable difference (mean Ra)

- Exact noncentral-t calculation: $D_{80}=12.98$ nm at the current
  effective $n=4$ (paper: 13 nm).
- Closed form $(t_{0.975}+t_{0.8})\sigma\sqrt{2/n}$: 12.93 nm (paper: 12.9 nm).
- Projected for $k=5$ sessions/ball: 11 nm (paper: 11 nm).
- Other descriptors (current / projected): RONq 24 / 20; RONt 315 / 269;
  $L_\infty$ 159 / 136 (all nm).

## 5. Monte Carlo uncertainty budgets (M = 10 000 trials)

Type A: Student-t between kept revolutions; leave-one-out jackknife for the
revolution-averaged profile. For the 2-revolution session A2, the jackknife
is replaced by the half-range of the two per-revolution descriptor values
(u_A = 11.11 nm for mean Ra) — jackknife needs ≥3 revolutions.

Type B inputs (Gaussian): height-scale calibration 5%, wavelength 1 nm at
532 nm, stage angle 0.0003° global + 3e-4° per-frame jitter, closure drift
100 nm/rev. Standard error of $u_B$ below 1% at M = 10 000.

Expanded uncertainties U95 (k=2), mean Ra per session (nm):

| A2 | A3 | A4 | A5 | B1 | B2 | B3 | B4 |
|---|---|---|---|---|---|---|---|
| 25.7 | 19.5 | 10.5 | 20.3 | 52.8 | 20.0 | 105.8 | 10.9 |

Paper: "ranges from 11 nm to 106 nm (median 20 nm)" — consistent
(A4 = 10.5 ≈ 11; B3 = 105.8 ≈ 106; median of the eight values ≈ 20).

Session A4 (cleanest): U95 = 47 nm (RONt), 11 nm (RONq), 11 nm (Ra) — paper
states 47/11/11 nm.

Coverage check (A4, 10 000 MC samples): the $k=2$ interval contains the
95%–98% of the propagated distributions across sessions, supporting the
$k=2 \approx 95\%$ claim in the paper.

## 6. Sensitivity analyses (session A4, drops {0,5,6})

### Harmonic removal order (mean RONt, nm)

| n=1 | n=2 | n=4 | n=6 | n=8 | n=10 |
|---|---|---|---|---|---|
| 834.8 | 306.9 | 220.6 | 220.7 | 161.4 | 147.6 |

Mean RONq 221 → 29 nm and mean Ra 196 → 24 nm from LSC-only to n=8.
Paper: 835/161 nm (RONt), 221/29 nm (RONq), 196/24 nm (Ra).

### Slip-rejection threshold

Thresholds 30, 45, 60, 75, 90 all produce the identical drop set {0, 5, 6}
and identical descriptors. Paper statement confirmed.

### Spline strength

dof = 10, 20, 40, 80: identical descriptors within the reported precision.
Paper statement confirmed.

### Closure correction

Pooled RONt with closure = 423.8 nm; without = 538.2 nm. Paper:
"424 nm against 538 nm without closure". Confirmed.

### Synthetic harmonic injection (A4)

100 nm sinusoids added to the phase sequence before processing:
- order 6: Δpooled RONt = −0.3 nm → removed together with the fitted
  harmonics n ≤ 8 (expected).
- order 12: Δpooled RONt = +106.5 nm, Δmean Ra = +43.5 nm → passed through
  to the descriptors (expected).

### Revolution-to-revolution correlations (A4 kept revolutions)

Pearson r over the 0.5° bins: range −0.31 to 0.54 (no strong correlation).

## 7. Audit notes

- All manuscript numbers trace to the recomputed values above; differences
  between manuscript and raw computations are rounding only.
- Figure values checked against `fig3_harmonics.pdf` annotations:
  RONt 835/161 nm, RONq 221/29 nm, Ra 196/24 nm.
- Table I, Table II and Fig. 4 values match `balls_summary.csv`.
- Uncertainty values in the paper's `balls_summary.csv` U95 columns were
  refreshed after the M = 10 000 recomputation (16 cells, 8 sessions × 2).
