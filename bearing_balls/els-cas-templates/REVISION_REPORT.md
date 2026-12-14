# REVISION_REPORT.md — measurement manuscript, second critical review

## Verification of the manuscript-version discrepancy

The first review's uploaded PDF/tex were identical to the reviewed files
because **all computational work was completed in the repository but the
manuscript had not yet been regenerated**. The analyses were committed
(git) before the text revision. This is now corrected: the revised text
lives in the **main manuscript** (`manuscript.tex` / `manuscript.pdf`),
which was rebuilt from the verified numerical outputs on 2026-12-14
(final commit `9ddd112`, 14 pages, 0 errors, 0 undefined citations),
together with the compiled supplementary material
(`supplementary.tex` / `supplementary.pdf`, 4 pages).

## Point-by-point implementation status

| Reviewer comment | Status | Evidence |
|---|---|---|
| Separation observable vs total form | RESOLVED | Prior-free bound Eq. in Sec. 4.6; three-level hierarchy in Conclusions; total-RMS estimates relabelled conditional (Level III) |
| Differential harmonic-injection estimator | RESOLVED | Sec. 3.2 rewritten: paired $\pm$ injection, $G_k^2$, complex response $H_{jk}$; Sec. 4.1 reports gains 0.92–1.00, leakage ≈ 0, phase 0.25°/order |
| "Complete chain" wording | RESOLVED | Renamed "post-decoding processing transfer operator"; abstract updated |
| Revolution coherence | RESOLVED | P_coh/P_inc diagnostics added (`fig_coh_inc.pdf`); causal claim softened; circular statistics of best shifts: R ≤ 0.5 for 7/8 sessions, circular sd 66–119° (Sec. 4.4, suppl. Table 4) |
| Closure-drift validation | RESOLVED | Six scenario runs 25–1000 nm/rev on Fujitsu; 100 nm labelled conditional; empirical overlap-residual check from the 40° re-measured sector: median absolute per-bin difference 25.9 nm (IQR 21.8–42.8, max 127 nm), mean bias 4.6 nm over 31 retained revolutions (`overlap_validation.py`, suppl. Table 5) |
| Hierarchical uncertainty | RESOLVED | Between-session ≠ intermediate-precision distinction stated; variance-component decomposition of mean-profile Ra: total sd 6.9 nm, within-ball sd 5.5 nm, between-ball variance 18 nm², equator/remount confounding declared (`review_remaining.py`) |
| Observability matrix | RESOLVED | Sec. 4.6: B matrix, full rank, condition ≈6; conditioning figure |
| Prior-independent bounds | RESOLVED | 42–71 nm (ball 1), 27–46 nm (ball 2) |
| Independent simulation validation | RESOLVED | 9 families, bias ≤ 18 nm², ANISO observable fraction 0, errors 79→11 % (N=4→256); Sec. 4.9 |
| Banach ablation | RESOLVED | M1–M5: RONq alone best (5.4 % clean); negative result reported (Sec. 4.9) |
| Specimen-specific planning | RESOLVED | 42/14 equators (10 %), 169/55 (5 %), bootstrap CIs of CV, fixed-surface variance 1.48× population formula |
| Independent physical validation | NOT POSSIBLE with current data | Declared; paper positioned as observability study; WLI/FV protocol planned |
| Supplementary restructuring | RESOLVED | Single `supplementary.tex` (4 pages, compiled clean): hardware/execution log, 3D renders, transfer curves, closure scenario table, validation table, ablation, variance section, registration/closure/variance diagnostics |
| 30-page limit | PASS | 14 pages |

## New mathematical verification (second review, §4)

The variance formula for the rotation-averaged estimator was re-examined.
For an ensemble of Gaussian random surfaces $\mathrm{Var}(q)=4\sum\sigma_k^4$.
For **random orientations of one fixed surface**, cross-order covariances
do not vanish: Monte Carlo over 5000 great circles of the ball-1
calibration gives variance **1.48× larger** (346 290 vs 233 463 nm⁴),
i.e. ≈10 vs ≈7 equators for 10 % SE. Both experiments are now
distinguished explicitly in the Discussion
(`fixed_surface_variance.py/.json`).

## Build and checksums

- Source: `bearing_balls/els-cas-templates/manuscript.tex`
- Build: pdflatex ×3 + bibtex (TinyTeX), 14 pages, 0 errors,
  0 undefined citations, 1 benign class overfull (keywords artifact,
  also present in the official cas-sc sample).
- Supplementary: `supplementary.tex`, 4 pages, 0 errors, 0 undefined,
  0 overfull.
- SHA-256:
  - `manuscript.pdf`: `aa7d57f745f4b0b1fe44cf7b40fd602faaeda1e18d6ce859c529a2c49164a503`
  - `manuscript.tex`: `ff3e1a5252af5966d5275e88fe2a9391ea257c7f04d58cecde8bbe886e65a551`
  - `supplementary.pdf`: `d544f00d590ec30b279597f8dfedfa4bcc170ca0ed5c9d9f7e108ac87d0b3d5c`
  - `supplementary.tex`: `9e53a0a1d77bc03f04fe4e6abd5804665be8af53bdb4e29fdaf0af256ad6798e`

## Remaining blockers

None. All first-review major comments and the second-review §4
mathematical issue have been addressed with computed results, and both
the main manuscript (14 pages) and the supplementary material (4 pages)
compile cleanly.
