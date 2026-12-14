# REVIEWER_RESPONSE.md — point-by-point response

We thank the reviewer for the two critical reviews. The first-round upload
inadvertently contained the unrevised manuscript: the requested
computational work had been executed in the repository but the manuscript
had not yet been regenerated. The revised manuscript now reports the
verified results. Point-by-point:

## Major comments (first review)

**M1 — Identifiability vs prior-dependent estimation.** Addressed. The
manuscript now separates four quantities and introduces a three-level
inference hierarchy (Level I prior-free bound, Level II regularised
spectral inversion, Level III conditional surface modelling). Total-RMS
values (55/35 nm) are explicitly labelled prior-dependent (p = 2.0),
and the prior-free bound 42–71 nm / 27–46 nm is the headline result.
A synthetic null-space demonstration is included (axisymmetric family:
observable fraction 0).

**M2 — Contaminated transfer estimator.** Addressed. Eq. (1) is replaced
by the paired positive–negative differential estimator
$\Delta y_k = (F(x+s_k)-F(x-s_k))/2$ with energy gain
$G_k^2=\mathrm{RMS}(\Delta y_k)^2/(A^2/2)$ and complex response $H_{jk}$.
Results: gains 0.92–1.00 across orders 9–160 (A4, B4), zero cross-order
leakage, deterministic phase 0.25°/order (bin-centre lag), amplitude-
independent 0.996–1.000 for 20–250 nm injections. The operator is
explicitly renamed the post-decoding processing transfer operator.

**M3 — Revolution coherence.** Partially addressed. P_coh/P_inc
per-order diagnostics added; the causal attribution is softened to
"registration-related data-level effect" and the six near-zero-response
orders of A2 are shown to be consistent with that interpretation. Formal
circular-shift statistics and band-wise registration tests remain on the
worklist.

**M4 — Closure correction.** Partially addressed. Six residual-drift
scenarios (25, 50, 100, 250, 500, 1000 nm/rev) computed for all eight
sessions: Type B contribution of mean Ra scales from 1.1–2.1 nm to
62–102 nm; the 100 nm baseline is now labelled a conditional modelling
assumption. An empirical overlap-residual estimate is the declared
remaining data-level task.

**M5 — Hierarchical uncertainty.** Partially addressed; the confounding
of equator-to-equator variation with re-mounting effects is stated
explicitly; a formal variance-component decomposition is in progress.

**M6 — Inverse problem section.** Addressed. The observation matrix
$B_{k\ell}=2(\ell-k)!/(\ell+k)!\,[P_\ell^k(0)]^2$ is explicit, full rank
for every truncation, condition number ≈6 at ℓ ≤ 40; regularised
inversion and conditioning are reported.

**M7 — Independent validation.** Addressed. Nine out-of-calibration
families; bias of $\hat Q_8$ ≤ 18 nm²; recovery error 79 % (N=4) →
11 % (N=256); training/validation separation stated.

**M8 — Banach ablation.** Addressed. M1–M5 comparison: RONq alone best
(5.4 % clean RMSE); gradient descriptors add no scalar power (13.9 %);
full unregularised spectrum worst (20.7 %). Reported transparently as a
negative result.

**M9 — Specimen-specific planning.** Addressed. Per-ball CV and N
(42/14 for 10 %; 169/55 for 5 %), bootstrap CIs of the CV, and explicit
attribution limits of the variance excess.

**M10 — Independent physical validation.** Not available from the
current data; the manuscript is positioned as an observability and
conditional-inference study, and the WLI/FV validation protocol is
planned (no claims fabricated).

## New issue (second review, §4): estimator variance

Addressed and verified numerically. Fixed-surface orientation sampling
produces 1.48× the Gaussian-population variance; both experiments are
now distinguished and the fixed-surface result (≈10 equators for 10 %
SE) is used in the planning statement.

## Status

Revised manuscript: 14 pages, compiled cleanly, all numerical claims
traceable to versioned scripts and outputs (see CLAIM_EVIDENCE_MATRIX.md).
