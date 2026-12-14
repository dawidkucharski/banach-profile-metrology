# CLAIM_EVIDENCE_MATRIX.md

Every quantitative claim in the revised manuscript maps to an executable
script and a versioned output in
`bearing_balls/els-cas-templates/` (project root `.venv/bin/python`).

| # | Manuscript claim | Script | Output |
|---|---|---|---|
| 1 | Differential gains 0.92–1.00 (A4/B4), A2 0.79–1.00; leakage ≈ 0; phase 0.25°/order | `transfer_differential.py` (Fujitsu, 495 configs, 596 s), `transfer_differential_aggregate.py` | `transfer_differential.json/.txt`, `differential/*/*.json`, `fig_transfer_differential.pdf` |
| 2 | Suppression orders 1–8 (G < 1e-3) | same | same |
| 3 | Amplitude independence 20–250 nm (0.996–1.000) | same (a20/a250 rows) | same |
| 4 | Noise-corrected bounds S_>=9: 35–59 / 21–35 nm (Q̃8 = 1241/428 nm², bias 493/267 nm²); coherent 42–71/26–44 as upper-biased reference; envelopes 12–82 / 16–41 nm | `bandwidth_bounds.py`, `uncertainty_chain.py` | `bandwidth_bounds.json`, `uncertainty/uncertainty_chain.json` |
| 5 | Matrix full rank, cond ≈6 at L=40 | `review_items.py` | `review_observability.json`, `fig_matrix_conditioning.pdf` |
| 6 | Per-ball CV 0.65/0.37, N=42/14 (10 %), 169/55 (5 %), bootstrap CIs | `review_items.py` | `review_observability.json` |
| 7 | Fixed-surface variance 1.48× population; ≈10 equators (10 %) | `fixed_surface_variance.py` | `fixed_surface_variance.json/.txt` |
| 8 | P_coh/P_inc diagnostics | `review_items.py` (uses `spectral_orders.py` outputs) | `fig_coh_inc.pdf` |
| 9 | Closure scenarios 25–1000 nm → u_B 0.9–2.1 → 62–102 nm | `closure_scenarios.py` (Fujitsu, 136 s) | `closure_scenarios/*.json` |
| 10 | Validation: 10 families incl. corrected axisymmetric + null-space; obs. fraction defined; bias ≤ 30 nm² | `validation_populations.py` | `validation_populations.json/.txt` |
| 11 | Ablation M1–M5 (5.4/7.1/13.9/8.3/20.7 % clean) | `banach_ablation.py` | `banach_ablation.json/.txt` |
| 12 | Observable aggregate 1784/739 nm², Welch p=0.17 | `observable_aggregate.py` | `observable_content.json/.txt` |
| 13 | Descriptor-based reconstruction 49–64 / 34–45 nm | `descriptor_reconstruction.py` | `descriptor_reconstruction.json/.txt`, `fig_descriptor_reconstruction.pdf` |
| 14 | Zero-bias rotation-average estimator (bias < 0.4 nm² on 1784 nm²) | `estimator_demo.py` | `estimator_demo.json/.txt`, `fig_estimator_mc.pdf` |
| 15 | Session descriptors/uncertainties, coherence table (all 8 sessions) | `journal_calculations.py`, `recompute_bearing_ball_subset.py` | `session_coherence.json`, `balls_summary.csv` |
| 16 | Cross-machine reproducibility (RONq 29.23 nm both machines) | Fujitsu `transfer_all_sessions.py` (1272 configs, 750 s) | `transfer_all_sessions.json/.txt`, `partials_all/` |
| 17 | Sphere maps + coverage 88–89 % (p=2.0) | `sphere_visualisation.py` (Fujitsu) | `fig_sphere_maps.pdf`, `map_validation.json`, `3d_views/` |
| 18 | Circular registration statistics: R ≤ 0.5 (6/8 sessions), circular sd 66–119° | `review_remaining.py` (Fujitsu) | `remaining/remaining.json`, suppl. Table 5 |
| 19 | Empirical overlap-residual check: median abs. 25.9 nm (IQR 21.8–42.8, max 127 nm), bias 4.6 nm over 31 revolutions | `overlap_validation.py` (Fujitsu, 8 sessions) | `overlap/overlap_residual.json` |
| 20 | Variance components of mean-profile Ra: total sd 6.9 nm, within-ball sd 5.5 nm, between-ball variance 18 nm² | `review_remaining.py` (Fujitsu) | `remaining/remaining.json` |
| 21 | Spherical-harmonic audit T1–T6: retained fraction w_10 = 0.352394 independent of m; axisymmetry visible at l=10; null space = degree ≤8 | `sh_audit.py` (Fujitsu, 300 circles/test) | `audit/sh_audit.json/.txt` |
| 22 | Corrected ANISO (axisymmetric high-degree, obs. fraction 1.00) and NULL family (obs. fraction 0) | `validation_populations.py` | `validation_populations.json/.txt` |
| 23 | Finite-band weights w_l^(8,M), conditional D=40/160 bounds (37.8–59.3/22.2–34.8; 35.8–59.3/21.0–34.8); unconditional S_>=9 bounds 35–59/21–35 (noise-corrected); leakage sensitivity 3–11% | `bandwidth_bounds.py` | `bandwidth_bounds.json/.txt` |
| 24 | Registration: η_A ≤ 0.70, shift-based registration does not raise coherent power; held-out band B confirms; coherent Q8 fraction 26–69% | `registration_analysis.py` (Fujitsu) | `registration_analysis.json/.txt`, `registration/fig_registration.pdf` |
| 25 | Eight-session differential transfer: gain 0.92–1.00 settled, amplitude/phase sweeps, 20°/rev misregistration experiment, absolute leakage | `transfer_differential_all.py` + `transfer_aggregate_all.py` (Fujitsu, 1392 configs) | `differential_all/*.json`, `transfer_all_summary.json/.txt`, `fig_transfer_all.pdf`, `fig_transfer_per_session.pdf` |
| 26 | Closure LOO validation: per-sweep drift unpredictable across revolutions (LOO err 136–1411 nm) | `closure_loo.py` (Fujitsu) | `closure_loo.json/.txt` |
| 27 | Uncertainty chain MC through Q8/descriptors; noise-corrected Q8; Type B reconciliation | `uncertainty_chain.py` (Fujitsu, 20 trials × 13 jobs) | `uncertainty/uncertainty_chain.json/.txt` |
| 28 | Fair three-target ablation (Q8, S_obs, degree spectrum; same CV, log features, intercept): M1–M4 0.05–0.20/0.03–0.14; M5 best on calibration shapes, fails on sparse families; Banach first on T3 sparse-degree families | `ablation_v3.py` | `ablation_v3.json/.txt`, `fig_ablation_v3.pdf` |
| 29 | Fixed-surface variance distribution: ratio 0.87–1.37 (median 1.01) across 7 surfaces; 1.48 is one realisation | `fixed_surface_multi.py` | `fixed_surface_multi.json/.txt` |
| 30 | Null-space counterexample figure (identical filtered statistics, different total RMS) | `null_space_fig.py` | `fig_null_space.pdf` |

Deterministic seeds: 20261212/20261213/20261214 per script; recorded in
`REPRODUCIBILITY_journal-v1.0.md`. All heavy jobs ran on the Fujitsu
backend; Aurora performed light aggregations and typesetting only.
