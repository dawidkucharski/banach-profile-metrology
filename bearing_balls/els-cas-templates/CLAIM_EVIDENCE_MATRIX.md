# CLAIM_EVIDENCE_MATRIX.md

Every quantitative claim in the revised manuscript maps to an executable
script and a versioned output in
`bearing_balls/els-cas-templates/` (project root `.venv/bin/python`).

| # | Manuscript claim | Script | Output |
|---|---|---|---|
| 1 | Differential gains 0.92–1.00 (A4/B4), A2 0.79–1.00; leakage ≈ 0; phase 0.25°/order | `transfer_differential.py` (Fujitsu, 495 configs, 596 s), `transfer_differential_aggregate.py` | `transfer_differential.json/.txt`, `differential/*/*.json`, `fig_transfer_differential.pdf` |
| 2 | Suppression orders 1–8 (G < 1e-3) | same | same |
| 3 | Amplitude independence 20–250 nm (0.996–1.000) | same (a20/a250 rows) | same |
| 4 | Prior-free bound 42–71 / 27–46 nm | `review_items.py` | `review_observability.json/.txt` |
| 5 | Matrix full rank, cond ≈6 at L=40 | `review_items.py` | `review_observability.json`, `fig_matrix_conditioning.pdf` |
| 6 | Per-ball CV 0.65/0.37, N=42/14 (10 %), 169/55 (5 %), bootstrap CIs | `review_items.py` | `review_observability.json` |
| 7 | Fixed-surface variance 1.48× population; ≈10 equators (10 %) | `fixed_surface_variance.py` | `fixed_surface_variance.json/.txt` |
| 8 | P_coh/P_inc diagnostics | `review_items.py` (uses `spectral_orders.py` outputs) | `fig_coh_inc.pdf` |
| 9 | Closure scenarios 25–1000 nm → u_B 0.9–2.1 → 62–102 nm | `closure_scenarios.py` (Fujitsu, 136 s) | `closure_scenarios/*.json` |
| 10 | Validation: 9 families, bias ≤ 30 nm², observable fractions, 79→11 % | `validation_populations.py` | `validation_populations.json/.txt` |
| 11 | Ablation M1–M5 (5.4/7.1/13.9/8.3/20.7 % clean) | `banach_ablation.py` | `banach_ablation.json/.txt` |
| 12 | Observable aggregate 1784/739 nm², Welch p=0.17 | `observable_aggregate.py` | `observable_content.json/.txt` |
| 13 | Descriptor-based reconstruction 49–64 / 34–45 nm | `descriptor_reconstruction.py` | `descriptor_reconstruction.json/.txt`, `fig_descriptor_reconstruction.pdf` |
| 14 | Zero-bias rotation-average estimator (bias < 0.4 nm² on 1784 nm²) | `estimator_demo.py` | `estimator_demo.json/.txt`, `fig_estimator_mc.pdf` |
| 15 | Session descriptors/uncertainties, coherence table (all 8 sessions) | `journal_calculations.py`, `recompute_bearing_ball_subset.py` | `session_coherence.json`, `balls_summary.csv` |
| 16 | Cross-machine reproducibility (RONq 29.23 nm both machines) | Fujitsu `transfer_all_sessions.py` (1272 configs, 750 s) | `transfer_all_sessions.json/.txt`, `partials_all/` |
| 17 | Sphere maps + coverage 88–89 % (p=2.0) | `sphere_visualisation.py` (Fujitsu) | `fig_sphere_maps.pdf`, `map_validation.json`, `3d_views/` |
| 18 | Circular registration statistics: R ≤ 0.5 (7/8 sessions), circular sd 66–119° | `review_remaining.py` (Fujitsu) | `remaining/remaining.json`, suppl. Table 4 |
| 19 | Empirical overlap-residual check: median abs. 25.9 nm (IQR 21.8–42.8, max 127 nm), bias 4.6 nm over 31 revolutions | `overlap_validation.py` (Fujitsu, 8 sessions) | `overlap/overlap_residual.json`, suppl. Table 5 |
| 20 | Variance components of mean-profile Ra: total sd 6.9 nm, within-ball sd 5.5 nm, between-ball variance 18 nm² | `review_remaining.py` (Fujitsu) | `remaining/remaining.json` |

Deterministic seeds: 20261212/20261213/20261214 per script; recorded in
`REPRODUCIBILITY_journal-v1.0.md`. All heavy jobs ran on the Fujitsu
backend; Aurora performed light aggregations and typesetting only.
