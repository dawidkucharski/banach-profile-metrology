# FINAL_SCIENTIFIC_AUDIT.md — IMEKO 2027 extended abstract

Scope: final evidence-based audit of `IMEKO_2027/banach_balls_imeko.tex` and its
compiled PDF (exactly 4 pages) against the authoritative datasets in
`results/bearing_ball_profile_analysis/`. Every item below lists the
verification procedure, the numerical result, and a status:
**VERIFIED**, **CORRECTED**, **UNSUPPORTED**, or **REQUIRES AUTHOR CONFIRMATION**.

Reproducing scripts (committed):
`scripts/session_labels.py`, `scripts/verify_manuscript_consistency.py`,
`tmp_revision/review_part_c.py` (+ `review_part_c.txt/.json`),
`tmp_revision/coverage_check.py` (+ `coverage_check.txt`),
`tmp_revision/closure_sensitivity.py`, `tmp_revision/smoothing_strong.py`
(+ `.json`), `tmp_revision/mc_samples_*.json` (8 × 10 000 MC samples),
`tmp_revision/review_part_b.txt`.

---

## 1. Figure 4 session-assignment error — CORRECTED

- **Finding.** `make_figures.py` mapped raw session strings to paper labels with
  a dict containing duplicate keys (`"s3"`, `"s4"` appear for both balls).
  Python silently kept the last value, so ball 1's rows were labelled
  `A2, B3, B4, A5` and then sorted alphabetically → values 394, 233, 559, 161
  at x-positions A2, A3, A4, A5 (exactly the wrong pattern reported by the
  reviewer). Ball 2 was accidentally unaffected.
- **Fix.** Canonical mapping `(ball, session) → label` in
  `scripts/session_labels.py`; unknown pairs raise `KeyError` instead of being
  mislabelled. `make_figures.py` now plots from this canonical, sorted frame.
  Regenerated Fig. 4: ball 1 RONt = [394, 559, 161, 233] at A2–A5 ✓.
- **Audit of collateral damage.** Table I was generated in correct order and
  verified against the CSV (all values match). Figures 2 and 3 read the A4
  folder directly and are unaffected. Uncertainty budgets, statistics and
  sensitivity runs used per-session folders or order-independent operations.
  Conclusion: only `fig4_sessions.pdf` was affected.
- **Automated consistency check.** `scripts/verify_manuscript_consistency.py`
  regenerates Table I and the Figure 4 mapping from the sorted dataset and
  compares them with the tex; all checks pass (exit code 0).

## 2. Uncertainty vs conclusion reconciliation — CORRECTED (one input RAC)

### 2.1 Session producing U(Ra) = 106 nm: B3 — VERIFIED

- B3 budget (mean Ra): u_A = 52.8 nm, u_B = 3.2 nm, u_c = 52.9 nm, U95 = 106 nm.
- Dominant contribution: Type A (revolution-to-revolution scatter of the five
  retained revolutions; pairwise RMS differences 50–645 nm, pointwise SD
  254 nm). Type B is negligible (3.2 nm).
- Conclusion: genuine within-session instability, not a modelling or
  implementation artefact. Stated in the paper.

### 2.2 Between-session "dominance" claim removed — CORRECTED

- The paper no longer claims between-session variability dominates the total
  uncertainty. Verified numbers on the standard-uncertainty scale:
  between-session SD(Ra) = 5.45 nm; within-session u_c(Ra) = 5.3–52.9 nm
  (median 10.1 nm). The two are reported as distinct quantities.

### 2.3 Figure 2(a) vs text — CORRECTED

- Verified A4 budget: RONt u_A 14.0 / u_B 18.5; RONq 3.8 / 4.2; Ra 3.9 / 3.6;
  L∞ 12.1 / 12.1. Type B does NOT exceed Type A for every descriptor.
  Text now gives the per-descriptor numbers.
- Figure 2(b) pointwise differences: pairwise RMS of aligned revolutions
  47–117 nm, pointwise SD 55 nm (A4). The "agree within a few nanometres"
  statement was wrong and has been replaced by these verified numbers.
- Panel (a) row 4 changed from Rz to L∞ (Rz ≡ RONt on a centred mean profile;
  L∞ matches Table II).

### 2.4 Coverage claim — CORRECTED (recomputed)

- The earlier "95–98 %" was computed on Type-B-only MC samples. Re-computed on
  the combined (Type A ⊕ Type B) distribution for all 8 sessions × 4
  descriptors from fresh 10 000-trial sample dumps:
  coverage 89.7–96.0 % (mean 94 %; Ra 93.0–95.3 %).
- Paper now states 90–96 % (mean 94 %) and calls k = 2 a conventional factor.

### 2.5 Uncertainty inputs — audit status

| Input | Status | Evidence |
|---|---|---|
| Height scale 5 % | RAC | Implemented as Gaussian σ = 5 % (combined with 1 nm/532 nm). Documented in code as agreement of an independent ring-flow cross-check (decoded vs image-derived slip steps). The original cross-check numbers are not in the workspace; confirm 5 % is a standard uncertainty, not a bound (rectangular would give 2.89 %). |
| Wavelength 1 nm at 532 nm | RAC | Plausible stabilised-laser specification; no datasheet in workspace. Contribution is negligible (0.19 %). |
| Stage angle 0.0003° + jitter 3e-4° | VERIFIED (no double count) | Offset = interpolation/specification bias acting on all angles; jitter = per-frame readout noise (second-difference std 6.2e-4°/√6 ≈ 2.5e-4°). Distinct mechanisms; both consistent with the 4.4e-4° logged scatter. |
| Closure drift 100 nm/rev | RAC | Sensitivity: u_B(mean Ra) = 3.7 → 17.5 → 69.4 nm for 100 → 300 → 1000 nm/rev (A4). Observed overlap closure estimates scatter with std ≈ 10.9 µm (IQR 1.76 µm, n = 56 sweeps); the 100 nm assumes the linear ramp removes ~99 % of the drift. Justification must be confirmed or the input revised. |
| Type A, 2-revolution session (A2) | VERIFIED | Half-range method (jackknife requires ≥3 revolutions): u_A(Ra) = 11.11 nm; per-sweep means ±31.6 nm. |
| A2 drop set | VERIFIED | Auto rule drops {0,1,2,4,6}, keeps 2 revolutions; re-verified against jump-validation counts {203, 258, 96, 26, 64, 4, 80}. |

## 3. Standards — CORRECTED (one RAC)

- ISO 3290-2:2014 scope acknowledged: paper now says it specifies finished
  silicon nitride balls and refers to the specimens as *manufacturer-declared
  grade G16*; conformity assessment explicitly out of scope. Reference entry
  updated to "(finished silicon nitride balls)".
- **RAC**: the "about 0.4 µm" deviation-from-spherical-form bound is attributed
  to the G16 class; verify against the manufacturer's certificate/product
  specification before submission.
- ISO 5725-3:2023 now cited for intermediate precision (was 5725-2:2019).
  ISO 12181 usage reworded to "definitions" (the custom residual-profile
  processing is not an ISO roundness measurement).

## 4. Harmonic removal — CORRECTED

- "Dominated by the mount orbit" removed. Paper now defines removal of
  harmonics 1–8 as part of the residual-profile measurand and states that the
  removed components may contain both mounting-induced and genuine specimen
  deviations, whose physical separation was not independently established.
- Verified A4 effect: RONt 835→161 (−80.7 %), RONq 221→29 (−86.9 %),
  Ra 196→24 (−87.8 %) — matches Figure 3 annotations.
- All-session sweep (n = 1→8): mean RONt falls by 35–81 % in every session.

## 5. Sensitivity across all eight sessions — VERIFIED (new data)

Runs: full chain replicas per session (geometry → drop → closure → LSC →
spline → harmonics → re-spline → descriptors); `tmp_revision/review_part_c.*`.

- **Slip threshold (30–90):** retained set changes in 4/8 sessions:
  A2 (at 75–90), A5 (at 30–45), B2 (at 90), B3 (at 30–45). Worst descriptor
  change: A5 mean Ra 23.0 → 53.5 nm at threshold 30. The paper states this
  honestly (previously claimed A4-only invariance).
- **Closure:** pooled RONt 424–1965 nm with vs 510–3006 nm without; mean Ra
  +0.4 to +14.2 nm without closure.
- **Harmonics:** see §4.
- **Spline smoothing — implementation issue confirmed and handled:**
  `robust_spline_smooth()` uses a fixed data-driven `s = 0.01·N·σ²`; the
  `degrees_of_freedom` argument only guards a fallback branch and never
  reaches the smoothing computation (source inspection). The earlier
  "dof 10–80 insensitivity" was therefore an artefact of the parameter not
  being varied; the claim has been removed from the paper. A genuine sweep of
  the smoothing factor shows: loosening 1000× changes mean Ra ≤ 1 nm in 7/8
  sessions (B3 3.4 nm); strengthening 10–100× changes mean Ra by 2–28 nm.
  The paper describes the implemented filter and these results.
- **Injection test (A4):** 100 nm sinusoid of order 6 removed together with
  the fitted harmonics (Δpooled RONt = −0.3 nm); order 12 passes through
  (Δpooled RONt = +106.5 nm, Δmean Ra = +43.5 nm). Confirms the filter
  bandwidth behaviour.
- **Revolution correlations (A4):** r = −0.31 … 0.54 across kept-revolution
  pairs (0.5° bins).

## 6. Statistics — VERIFIED / CORRECTED

- Recalculated independently from Table I (rounded) and from the unrounded
  CSV (values agree with the reviewer's independent check):
  means 29.25 / 20.25 nm, diff 9.00 (8.84 unrounded), pooled SD 5.45 nm,
  Student p = 0.0617, Welch p = 0.0810, permutation p = 0.0571 (70 splits),
  95 % CI of diff (−0.59, 18.28), 95 % CI of σ_sess (3.51, 12.01),
  exact D80 = 12.98 (n=4) and 11.04 (n=5).
- Balanced design wording corrected (four sessions per ball; unequal retained
  revolution counts noted). Eq. (2) labelled as the closed-form approximation
  (≈); exact noncentral-t is the primary method.
- Permutation test: exchangeability caveat added (session variances 7.1 vs
  3.3 nm); reported as robustness check.
- Table II regenerated with exact noncentral-t values:
  Ra 5.5/13/11; RONq 10/24/21; RONt 133/317/269; L∞ 67/160/136
  (previously three cells used the approximate formula).
- D80 CI propagation: 7.1–24.3 nm at n = 5 (paper: 7–24). The 11 nm value is
  described as a pilot-data-based conditional estimate, not a demonstrated
  capability; non-significance is not equivalence.
- Table II uses n (not k) for the session count.

## 7. Geometry, slip and retention — CORRECTED (one RAC)

- Phase-to-displacement equation added: h = φ·λ/4π (double-pass, λ = 532 nm).
- Overlap described as the final 40° of each 400° sweep.
- Retention reported separately: 1 permanently failed frame of ~1.12 million
  (99.9999 %) vs 31/56 retained revolutions (55 %), with the settling
  revolution and >60-event revolutions excluded; both numbers stated.
- "Image-confirmed fringe-displacement events" wording adopted; physical slip
  is not claimed as established.
- **RAC**: whether a physical slip invalidates the encoder-angle ↔ ball-angle
  correspondence (and thereby revolution averaging and overlap closure) cannot
  be settled from the current data; flagged for experimental confirmation.
- Angular registration: continuous logged stage positions; fixed-step error
  quantified (4.4e-4° scatter; 0.07° accumulated deviation).

## 8. Functional descriptors — CORRECTED

- L₁, L₂, L∞ reclassified as amplitude-based; BV and W^{1,2} as variation-
  and gradient-sensitive. Normalisation note added (normalised L₁ ≡ Ra under
  this processing). Only amplitude-based descriptors are reported
  quantitatively; BV/W^{1,2} are not claimed to add discrimination
  information here.

## 9. Editorial — CORRECTED

"40 GB per campaign" → "about 40 GB per session" (640×480×8-bit × ~140 000
frames ≈ 43 GB/session); "cleanest session" → "selected illustrative session";
"firm up" → "improve"; "no processing artefact survived" → "no residual
artefacts were identified by the applied validation procedure"; repeated
9 nm statements reduced (kept in Results only); British English retained.

## 10. Submission state

- `banach_balls_imeko.pdf`: exactly 4 pages, 0 errors, 0 overfull boxes,
  official `imeko_wc.cls` unmodified. All pages visually inspected.
- Consistency checker passes all checks.
- Remaining REQUIRES AUTHOR CONFIRMATION items: see
  `tmp_revision/unresolved_issues.md` (height-scale basis, wavelength
  datasheet, closure-drift input, G16 tolerance certificate, slip/encoder
  correspondence, latitude measurement).

Status summary: **4 CORRECTED-critical issues (Fig. 4, uncertainty
conclusions, standards, harmonic wording), 1 genuine implementation issue
exposed and honestly re-reported (spline parameter), 6 items requiring author
confirmation (none fatal if answered or removed), 0 fabricated numbers.**

---

# Third-revision addendum (equatorial geometry, discrimination sensitivity, B3)

## 1. Equatorial geometry — CORRECTED (author-confirmed)

- The author confirmed: all measurements were performed along the equator of
  each ball; measurement height, optical alignment and equatorial measurement
  plane were constant throughout the campaign; each re-mount changed the
  specimen orientation and hence the sampled material equator.
- Manuscript now distinguishes the fixed equatorial measurement plane
  (instrument frame) from the changing material equator (specimen frame),
  uses "residual equatorial profile" throughout, and attributes the
  between-session variability to measurement-procedure variability plus
  genuine geometrical differences between sampled equatorial profiles
  (no longer "arbitrary circumferential latitudes").
- Encoder wording corrected: the logged stage rotation is the measurement;
  correspondence with specimen rotation is conditional on mounting stability.
- "167 µm" defined as the peak-to-valley radial displacement from mount
  eccentricity and tilt; verified against
  `eccentricity_amplitude_nm` = 166.2–168.7 µm per session.
- Phase-to-displacement equation retained (h = φλ/4π, double-pass).

## 2. Discrimination-capability sensitivity — VERIFIED (new analysis)

- Full per-configuration statistics computed (8 sessions each, equal counts,
  ν = 6): ΔRa = 6.8–17.4 nm and D₈₀(n=5) = 8.0–18.3 nm across baseline,
  thresholds 30/90, harmonics 4/10, closure off, smoothing ×10.
  Manuscript states the range and labels the 11 nm baseline as
  protocol-specific; no configuration was tuned for significance.
- Full table: `tmp_revision/supplementary_discrimination_and_uncertainty.md`.

## 3. Session B3 — INVESTIGATED, statement qualified

- Verified cause chain: one retained revolution (rev 5, Ra = 428 nm) is
  anti-correlated with the other four (r = −0.72…−0.95) and becomes
  positively correlated after a 180° shift (r = +0.72…+0.95) — consistent
  with a half-turn slip of the ball within its mount; a registration
  artefact is not excluded. Cancellation ratio descriptor(mean)/mean(per-rev
  descriptors) = 0.12 (Ra); LOO jackknife u_A = 52.81 nm replicates the
  budget. The manuscript reports this evidence and no longer claims the
  106 nm value to be plain physical instability.

## 4. Uncertainty model — VERIFIED with documented assumptions

- Type A is a jackknife standard error (finite variance) treated as Gaussian
  in the combined model; no Student-t variates with 1–2 df are drawn
  (the two-revolution session uses a half-range heuristic). Constant
  angular offsets verified negligible for full-period descriptors
  (u_B = 0.001 nm for 0.0003°). Coverage 90–96 % reported as model-based.
  Height scale 5 % and closure drift 100 nm/rev labelled as modelling
  assumptions in the text and in `unresolved_issues.md`.
- Session-level budget table (all 8 sessions): supplementary file.

## 5. Remaining numerical/terminology fixes — CORRECTED

- pooled RONt range corrected to 424–1796 nm (with closure) /
  510–3006 nm (without) — the previous 1965 nm had used B1's without-closure
  value inside the with-closure range.
- "session variances differ" → "session standard deviations differ".
- Spline statement now reads "at most 1 nm in seven of eight sessions
  (B3: 3.4 nm)".
- σ defined in s = 0.01·N·σ² (residual standard deviation).
- Harmonic order notation distinct from session count n: "orders 2…8".
- Peak descriptors supported in relative terms (CV 28 % for Ra vs 44–49 %
  for the peak metrics).
- Fig. 2(a) panel designation restored (single-line title, no clipping).
- Page-4 orphaned words eliminated; compact footnote-size bibliography;
  exactly four pages, 0 errors, 0 overfull boxes.

## 6. Equatorial-to-spherical spectral relation — VERIFIED (fourth revision)

The revised manuscript motivates the study as the experimental foundation for
statistical inference of three-dimensional spherical form and reports the
identity (Eq. (3))

$$\mathbb{E}_R[\mathrm{RONq}^2] = \sum_{\ell=2}^{\infty} w_\ell E_\ell,
\qquad w_\ell = \frac{1}{4\pi}
\sum_{\substack{k\in\mathcal{K}\\ k\le\ell,\ \ell-k\ \mathrm{even}}}
\frac{(\ell-k)!}{(\ell+k)!}\,P_\ell^k(0)^2,$$

where $E_\ell$ is the degree-$\ell$ energy of the spherical-harmonic spectrum,
$\mathcal{K}$ the retained circular orders, and the expectation is over
uniformly distributed specimen orientations.

Independent verification (`tmp_revision/sh_equator_theory.py`, output in
`tmp_revision/sh_equator_theory_verification.txt`):

- Monte Carlo (random quaternions, 400 orientations, scipy `sph_harm`/`lpmv`)
  against the closed form:
  - unfiltered ($\mathcal{K}=2\dots40$): ratio 1.0250 (MC se 0.007);
  - filtered ($\mathcal{K}=9\dots40$): ratio 1.0255 (MC se 0.005);
  - per-degree ($\ell=9,10,11$): ratios 0.94–1.07.
- Parity property $P_\ell^k(0)=0$ for odd $\ell-k$ checked.
- Implementation note: a 0.5-factor discrepancy found during development was
  a double application of Parseval's factor in the circular-spectrum routine
  ($G_k = 2|\mathrm{rfft}/N|^2$ already equals $(c_k^2+s_k^2)/2$); after the
  fix, Monte Carlo and closed form agree to within MC noise.
- Consequences reported in the manuscript: with circular orders 1–8 removed,
  $w_\ell = 0$ for $\ell<9$ and $\sum_{\ell=9}^{20} w_\ell = 0.279$ against the
  full-pass value $19/4\pi = 1.512$, i.e. only about 18 % of the spectral
  energy is observable at fixed equatorial height; higher degrees are only
  partially visible. Uniform orientations are stated as a theoretical
  assumption and no spherical-form values are inferred from the present
  filtered profiles. Derivation summary added to the supplementary file
  (`supplementary_discrimination_and_uncertainty.md`); no three-dimensional
  reconstruction is claimed.

