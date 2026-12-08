# FINAL SUBMISSION CHECK — imeko2027-v1.2

Status of every item from the final critical review (submission freeze),
verified on `banach_balls_imeko.pdf` (4 pages, 0 errors, 0 overfull boxes,
0 undefined references) and `banach_balls_imeko.tex`.

## Mathematical correctness — PASS

- Eq. (1): orthonormal $Y_{\ell m}$; $E_\ell=\frac{1}{4\pi}\sum_m|a_{\ell m}|^2$;
  $w_\ell=2\sum_{k=9}^{\ell}\frac{(\ell-k)!}{(\ell+k)!}P_\ell^k(0)^2$.
  Automated self-tests reproduce all independent reviewer reference values
  (0.75, 0.625, 0.859375, 0.370941, 0.352394, ...); Monte Carlo degree-2 with
  200 000 orientations gives 0.7494 ± 0.0011 (reviewer's independent MC
  0.7497). `tmp_revision/sh_equator_theory_verification.txt`.
- Added consequence: no finite upper bound on total RMS spherical-form
  deviation follows from ideally filtered equatorial observations alone.
- Ideal operator explicitly distinguished from the experimental chain;
  uniform orientations stated as a theoretical assumption, not verified by
  manual remounting; no 3D spherical-form estimates inferred.

## Statistics — PASS

- Student p = 0.062 (0.0617 unrounded), Welch p = 0.081, permutation
  p = 0.057 with exchangeability assumption stated, D80 13/11 nm,
  CI −0.6–18 nm, session-SD CI 3.5–12 nm → 7–24 nm propagated.
- Eq. (3) now states the assumptions: independent, normally distributed
  session observations per ball sharing a common variance.
- Spline parameter definitions restored: $s=0.01N\sigma^2$, $\sigma$ = SD of
  the $N$ residual samples.
- Descriptor terminology (RONt/RONq/Ra of the residual profile, not
  unrestricted roundness) retained throughout.

## Uncertainty — PASS

- $U_{k=2}$ notation; coverage sentence reworded: "the symmetric intervals
  defined by $U=2u_c$ contain 90–96 % (mean 94 %) of the combined model
  distributions; these coverage probabilities are model-dependent and not
  experimentally validated."
- Provisional/model-based labels, half-range heuristic labelled provisional,
  Gaussian normality caveat, 5 % height scale as assumed relative standard
  uncertainty, independence assumption for quadratic combination.
- B3: "angular misregistration or specimen slip (origin not established)";
  original revolution retained; diagnostic in
  `tmp_revision/b3_phase_diagnostic.txt`.

## Literature — PASS

- Mana 1994, Giardini–Mana 1998, Giardini–Ha 1994 (Meas. Sci. Technol. 5 (9)
  1048–1052) — all three verified against Crossref DOIs before inclusion.
- Contribution paragraph now includes the analytical observability result.

## Figures and layout — PASS

- Fig. 1: two setup photographs centred as an adjacent minipage group
  (no full-width separation), panel labels in caption.
- Fig. 2(a)/(b): each legend occupies its own dedicated grid row below the
  panel — structural impossibility of axis-label overlap.
- Fig. 3: panel height restored (4.4 × 2.6 in); Fig. 4: 13.6 × 2.3 in.
- Conclusions no longer stranded at the very bottom of page 3.
- Exactly four pages, official `imeko_wc.cls` template.

## Reproducibility — PASS

- Manuscript links to release `imeko2027-v1.2`:
  https://github.com/dawidkucharski/banach-profile-metrology/releases
- Supplementary material: `tmp_revision/supplementary_discrimination_and_uncertainty.md`
  (sensitivity table with p-values, session budgets, B3 diagnostics,
  spectral derivation and verification).
- `scripts/verify_manuscript_consistency.py`: ALL CHECKS PASS.

## Remaining author-confirmation items (no numerical impact)

See `tmp_revision/unresolved_issues.md`:
- 0.4 µm G16 tolerance: verify against SFERAX/RGPBALLS product
  documentation (ISO 3290-2 itself covers silicon nitride balls only).
- Horizontal measurement axis / beam path: confirm against optical
  documentation.
- Height-scale 5 % and closure-drift 100 nm/rev: author-documented
  modelling assumptions.
