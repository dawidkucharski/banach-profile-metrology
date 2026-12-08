# Reproducibility package — imeko2027-v1.5

Exact code and data used for the submitted manuscript
`banach_balls_imeko.tex` / `banach_balls_imeko.pdf` (5 PDF pages, ~4.05
content pages, IMEKO 2027 extended abstract). Git tag: `imeko2027-v1.5`
(EDAS compliance: hyperref in draft mode — no PDF links or bookmarks;
matplotlib figures re-exported with TrueType fonts, no Type 3; a few lines
spill onto page 5 so the upload satisfies the 4-page minimum).

## Manuscript build

```bash
cd IMEKO_2027
pdflatex -interaction=nonstopmode banach_balls_imeko.tex   # run twice
# requires: imeko_wc.cls, imeko_wc.bst, imeko.png, logo_IMEKO2027_v1.png,
#           setup_overview.jpeg, setup_ball_closeup.jpeg, fig3_uncertainty.pdf,
#           fig3_harmonics.pdf, fig4_sessions.pdf (all in IMEKO_2027/)
```

## Authoritative session-level dataset

- `results/bearing_ball_profile_analysis/balls_summary.csv`
  (variant `*_auto_h8_close`, 8 sessions A2–A5 / B1–B4).
- Canonical session labels and x-positions: `scripts/session_labels.py`.

## Figures

```bash
.venv/bin/python IMEKO_2027/make_figures.py              # fig3_harmonics.pdf, fig4_sessions.pdf
.venv/bin/python IMEKO_2027/make_uncertainty_figure.py   # fig3_uncertainty.pdf
```

## Descriptor computation (per session)

```bash
.venv/bin/python scripts/recompute_bearing_ball_subset.py \
  --in <raw session folder> --out <variant folder> --label <ball> \
  --harmonics 8 --log <raw folder>/position_log.txt --fps 20000 \
  --close-overlap --drop-sweeps <auto drop set>
```

## Uncertainty budgets (M = 10 000, Type A + Type B)

```bash
.venv/bin/python scripts/compute_descriptor_uncertainty.py \
  --variant results/bearing_ball_profile_analysis/<variant> \
  --n-mc 10000 [--dump-samples tmp_revision/mc_samples_<label>.json]
```

## Verification and audit (all re-runnable)

- `scripts/verify_manuscript_consistency.py` — regenerates Table I, the
  Figure 4 mapping and Table II from the dataset and checks them against the
  tex (exit 0 = pass).
- `tmp_revision/review_part_c.py` — full 8-session sensitivity suite
  (harmonics 1/2/4/6/8/10, thresholds 30–90, closure on/off, smoothing-factor
  sweep, revolution RMS differences); outputs `review_part_c.txt/.json`.
- `tmp_revision/coverage_check.py` — k = 2 coverage on the combined
  Type A ⊕ Type B distributions for all 8 sessions; outputs
  `coverage_check.txt`.
- `tmp_revision/closure_sensitivity.py` — closure-drift input sensitivity.
- `tmp_revision/smoothing_strong.py` — stronger-than-production smoothing.
- `tmp_revision/mc_samples_<label>.json` — 8 × 10 000 MC sample dumps.
- `tmp_revision/review_part_d.py` — B3 investigation, discrimination-capability
  sensitivity, angular-offset invariance, relative variability; outputs
  `review_part_d.txt/.json`.
- `tmp_revision/supplementary_discrimination_and_uncertainty.md` —
  discrimination sensitivity table and session-level uncertainty budgets.
- `tmp_revision/FINAL_SCIENTIFIC_AUDIT.md` — issue-by-issue audit with
  VERIFIED / CORRECTED / UNSUPPORTED / REQUIRES AUTHOR CONFIRMATION statuses.
- `tmp_revision/unresolved_issues.md` — items requiring author confirmation.

## Key verified numbers (manuscript vs data)

| Quantity | Value |
|---|---|
| Pooled between-session SD (mean Ra) | 5.45 nm (paper: 5.5) |
| Between-ball mean Ra difference | 8.84 nm (paper: about 9) |
| Student / Welch / permutation p | 0.0617 / 0.0810 / 0.0571 |
| 95 % CI of difference | (−0.59, 18.28) nm |
| 95 % CI of session SD | (3.51, 12.01) nm |
| D80 exact (n = 4 / n = 5) | 12.98 / 11.04 nm |
| D80 (n = 5) at CI bounds of SD | 7.1–24.3 nm |
| k = 2 combined coverage (all sessions) | 90–96 % (mean 94 %) |
| U(k=2)(mean Ra) range / median | 11–106 nm / 20 nm |
| A4 U(k=2) RONt/RONq/Ra | 47 / 11 / 11 nm |
| A4 u_A vs u_B (Ra) | 3.9 vs 3.6 nm |
| B3 u_A (Ra) | 52.8 nm |
| Harmonic removal A4 (RONt/RONq/Ra) | 835→161 / 221→29 / 196→24 nm |
| Harmonic removal, all sessions (RONt) | −35 % to −81 % (n = 1→8) |
| Retention | 31/56 revolutions kept; 1 of ~1.12 M frames failed |

## Spherical observability relation (Eq. (1))

- Script: `tmp_revision/sh_equator_theory.py` (automated self-tests +
  Monte Carlo); output: `tmp_revision/sh_equator_theory_verification.txt`.
- Conventions: orthonormal $Y_{\ell m}$,
  $E_\ell=\frac{1}{4\pi}\sum_m|a_{\ell m}|^2$,
  $w_\ell^{(K)}=2\sum_{k=K+1}^{\ell}\frac{(\ell-k)!}{(\ell+k)!}P_\ell^k(0)^2$.
- Reproduces all independent reviewer reference values (0.75, 0.625,
  0.859375, 0.370941, 0.352394, ...) and the 200 000-orientation
  degree-2 Monte Carlo (0.7494 ± 0.0011 vs 0.75).
- B3 diagnostic: `tmp_revision/b3_phase_diagnostic.py` / `.txt`.
- CV definition check: `tmp_revision/cv_check.py` (pooled session SD /
  grand mean: Ra 22 %, RONq 30 %, RONt 49 %, $L_\infty$ 46 %).
