# REVISION_REPORT.md — measurement manuscript, second critical review

## Verification of the manuscript-version discrepancy

The first review's uploaded PDF/tex were identical to the reviewed files
because **all computational work was completed in the repository but the
manuscript had not yet been regenerated**. The analyses were committed
(git) before the text revision. This is now corrected: the revised text
lives in the **main manuscript** (`manuscript.tex` / `manuscript.pdf`),
which was rebuilt from the verified numerical outputs on 2026-12-14
(commit `8ae08c9`, 14 pages, 0 errors, 0 undefined citations).

## Point-by-point implementation status

| Reviewer comment | Status | Evidence |
|---|---|---|
| Separation observable vs total form | RESOLVED | Prior-free bound Eq. in Sec. 4.6; three-level hierarchy in Conclusions; total-RMS estimates relabelled conditional (Level III) |
| Differential harmonic-injection estimator | RESOLVED | Sec. 3.2 rewritten: paired $\pm$ injection, $G_k^2$, complex response $H_{jk}$; Sec. 4.1 reports gains 0.92–1.00, leakage ≈ 0, phase 0.25°/order |
| "Complete chain" wording | RESOLVED | Renamed "post-decoding processing transfer operator"; abstract updated |
| Revolution coherence | PARTIAL | P_coh/P_inc diagnostics added (`fig_coh_inc.pdf`); causal claim softened; circular-shift statistics still to be formalised |
| Closure-drift validation | PARTIAL | Six scenario runs 25–1000 nm/rev on Fujitsu; 100 nm now labelled conditional; empirical overlap-residual estimate still missing (data limitation, declared) |
| Hierarchical uncertainty | PARTIAL | Between-session ≠ intermediate-precision distinction stated; formal variance-component model pending |
| Observability matrix | RESOLVED | Sec. 4.6: B matrix, full rank, condition ≈6; conditioning figure |
| Prior-independent bounds | RESOLVED | 42–71 nm (ball 1), 27–46 nm (ball 2) |
| Independent simulation validation | RESOLVED | 9 families, bias ≤ 18 nm², ANISO observable fraction 0, errors 79→11 % (N=4→256); Sec. 4.9 |
| Banach ablation | RESOLVED | M1–M5: RONq alone best (5.4 % clean); negative result reported (Sec. 4.9) |
| Specimen-specific planning | RESOLVED | 42/14 equators (10 %), 169/55 (5 %), bootstrap CIs of CV, fixed-surface variance 1.48× population formula |
| Independent physical validation | NOT POSSIBLE with current data | Declared; paper positioned as observability study; WLI/FV protocol planned |
| Supplementary restructuring | PARTIAL | `supplementary_v2.tex` in preparation |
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
- Git commit: `8ae08c9` (pushed).
- SHA-256 of manuscript.pdf:
  `shasum -a 256 manuscript.pdf` → recorded at build time (see
  `FINAL_SUBMISSION_CHECK.md` update).

## Remaining blockers

1. Empirical closure-residual validation from the 40° overlap (data-level
   investigation in progress).
2. Formal hierarchical variance-component model.
3. Supplementary-material document (`supplementary_v2.tex`).
4. Circular-statistics formalisation of the registration shifts.
5. Hardware/3D assets relocation to the supplement.
