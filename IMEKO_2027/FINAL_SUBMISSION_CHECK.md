# FINAL SUBMISSION CHECK — imeko2027-v1.5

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

## Uncertainty — PASS (revision 7 targeted check)

Per-input Type B contributions, session A4 (`tmp_revision/typeB_contributions.py`,
same Monte Carlo model as `scripts/compute_descriptor_uncertainty.py`,
n = 2000, seed 20261208):

| Input alone | mean RONt | mean RONq | mean Ra | pooled RONt |
|---|---|---|---|---|
| height scale 5 % | 7.9 | 1.4 | 1.2 | 20.8 |
| wavelength 1 nm | 0.3 | 0.05 | 0.04 | 0.8 |
| angle offset 0.0003 deg | 0.0 | 0.0 | 0.0 | 0.0 |
| angle jitter 0.0003 deg | 0.0 | 0.0 | 0.0 | 0.0 |
| closure drift 100 nm/rev | 16.7 | 4.0 | 3.4 | 61.1 |
| all combined | 17.6 | 4.0 | 3.4 | 63.2 |

The height scale alone reproduces the reviewer's multiplicative expectation
(0.05 x 161 / 29 / 24 nm = 8.1 / 1.45 / 1.20 nm), but the dominant Type B
input for every descriptor is the assumed residual closure drift
(100 nm/rev), followed by the height scale. The manuscript wording was
corrected from "height-scale-dominated" to "closure-drift-dominated".

Rounding check: unrounded A4 RONt budget u_A = 14.026, u_B = 18.524,
U(k=2) = 46.47 nm; the manuscript now reports 46 nm (was 47).

$U_{k=2}$ notation; coverage sentence reworded: "the symmetric intervals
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

## Figures and layout — PASS (revision 7)

- Fig. 1: two setup photographs centred as an adjacent minipage group with
  explicit panel labels (a)/(b) above each photograph.
- Fig. 2(a)/(b): each legend occupies its own dedicated grid row below the
  panel with enlarged spacing (hspace 0.55, taller legend rows) — the
  standalone exported figure was re-inspected: no axis-label/legend overlap.
- Fig. 3: panel height 4.4 x 2.6 in; Fig. 4: 13.6 x 2.3 in.
- Conclusions now start at the top of page 4.
- Exactly four pages, official `imeko_wc.cls` template.

## Reproducibility — PASS

- Manuscript links to release `imeko2027-v1.4`:
  https://github.com/dawidkucharski/banach-profile-metrology/releases/tag/imeko2027-v1.4
- Supplementary material: `tmp_revision/supplementary_discrimination_and_uncertainty.md`
  (sensitivity table with p-values, session budgets, B3 diagnostics,
  spectral derivation and verification).
- `scripts/verify_manuscript_consistency.py`: ALL CHECKS PASS.

## Remaining author-confirmation items (no numerical impact)

See `tmp_revision/unresolved_issues.md`:
- G16 grade retained as manufacturer-declared; the unsupported 0.4 µm
  numerical tolerance was removed (no documentary evidence for lot
  AO2601021 in the workspace or on the supplier's Al2O3 product page).
  If a certificate is available, the value can be reinstated.
- Horizontal measurement axis / beam path: confirm against optical
  documentation.
- Height-scale 5 % and closure-drift 100 nm/rev: author-documented
  modelling assumptions (the latter dominates Type B; flagged).

## EDAS upload compliance (v1.5)

- Bookmarks: `\PassOptionsToPackage{draft}{hyperref}` — zero `/Outlines`,
  zero `/URI` annotations in the compiled PDF.
- Fonts: matplotlib figures re-exported with `pdf.fonttype = 42`; no
  Type 3 fonts remain (DejaVuSans now TrueType).
- Page minimum: a few reference lines intentionally spill onto page 5
  (EDAS measured 3.92 content pages on v1.4; IMEKO permits 4–5 pages).
- Font size: the official `imeko_wc.cls` sets a 10 pt body (measured
  9.96 pt). This is the template's design value; the 11 pt EDAS check is
  generic and cannot be satisfied without modifying the official class.
- Abstract metadata: the comma after "(four per ball)" was added to the
  PDF abstract; update the EDAS metadata abstract to match the PDF text
  exactly (plain "(k = 2)", "80 % power", ellipses).

## Revision-7 wording refinements

- Observability vs identifiability: conclusions now state that the spectral
  relation "establishes which spherical degrees can contribute to the
  ideally filtered equatorial RMS energy and identifies a fundamental null
  space of the measurement operator" (no claim of identifying individual
  degree energies).
- Discrimination sentence replaced by the empirical-basis formulation.
- "Each session contributes one equatorial section of the same respective
  ball."
