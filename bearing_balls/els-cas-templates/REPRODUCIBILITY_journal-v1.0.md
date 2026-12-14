# Reproducibility package — journal-v1.0

Exact code, data and run logs for the Measurement (Elsevier) manuscript
`manuscript.tex` (single-author, cas-sc template). This package is **not
anonymised**: it records authors, machine names, code revisions and run
configuration in full.

- Author: Dawid Kucharski, Institute of Mechanical Technology,
  Poznan University of Technology, Piotrowo 3, 60-965 Poznań, Poland
- Manuscript: `bearing_balls/els-cas-templates/manuscript.tex`
- Git revision: `{{GITREV}}` (repository
  `interfero-AI-based-Banach`, branch `main`)

## Manuscript build

```bash
cd bearing_balls/els-cas-templates
pdflatex -interaction=nonstopmode manuscript.tex   # x3 with bibtex between
bibtex manuscript
# requires: cas-sc.cls, cas-common.sty, cas-model2-names.bst, journal.bib,
#           figs/setup_overview.jpeg, figs/setup_ball_closeup.jpeg,
#           fig_transfer_function.pdf, fig_spectral_orders.pdf
```

## Computing infrastructure (named)

| Role | Machine | Configuration |
|---|---|---|
| Primary workstation (analysis, figures, typesetting) | **Aurora** (macOS) | 12 cores / 24 threads, 128 GB RAM |
| Numerical backend | **Fujitsu** (`dawid-CELSIUS-M740power`, Ubuntu 22.04 LTS) | Xeon E5-2620 v3, 6 cores / 12 threads, 32 GB RAM |
| Interconnect | — | direct Gigabit Ethernet |

## Offloaded computations (Fujitsu)

Transfer-operator extension (orders 41–160) and amplitude/phase checks:

```bash
ssh dawid@192.168.2.2
cd ~/research/interfero-journal/runs/transfer-extension-20261212
tmux new-session -d -s transfer-ext \
  "MPLBACKEND=Agg python3 transfer_extension.py --mode extension --workers 12; \
   MPLBACKEND=Agg python3 transfer_extension.py --mode linearity --workers 12"
```

- 120 extension evaluations: **60 s** wall-clock, 12 workers.
- Linearity/phase checks: **30 s** wall-clock.
- Cross-machine validation: baseline mean-profile RONq of session A4 =
  **29.23 nm** on both Aurora and Fujitsu (bit-identical to the reported
  digit).
- Remote logs: `extension.log`, `linearity.log` (retrieved to Aurora as
  `bearing_balls/els-cas-templates/{extension,linearity}.log`).

### Sphere visualisation and reconstruction figures (Fujitsu)

The 3D rendering pipeline (heavy matplotlib CPU load) runs on the backend
so Aurora stays free:

```bash
ssh dawid@192.168.2.2
cd ~/research/interfero-journal/runs/visualisation-20261213
tmux new-session -d -s vis "MPLBACKEND=Agg python3 sphere_visualisation.py"
# inputs: sphere_visualisation.py, spectral_orders.json
# outputs retrieved to bearing_balls/els-cas-templates/:
#   fig_sphere_maps.pdf, fig_spectrum_recovery.pdf,
#   sphere_visualisation.{json,txt}, map_validation.json, 3d_views/
```

### Registration, closure and variance diagnostics (Fujitsu)

Circular registration statistics and the mean-profile Ra variance-component
decomposition (`review_remaining.py`) and the empirical overlap-residual
check on the raw 400-deg sweeps (`overlap_validation.py`):

```bash
ssh dawid@192.168.2.2
cd ~/research/interfero-journal/runs/remaining-20261214
nohup env MPLBACKEND=Agg python3 review_remaining.py --workers 8 > remaining2.log 2>&1 &
cd ~/research/interfero-journal/runs/overlap-20261214
nohup env MPLBACKEND=Agg python3 overlap_validation.py --workers 8 > overlap2.log 2>&1 &
```

- Inputs: `data/<8 sessions>/profile_analysis.csv` (remaining);
  `raw/<8 sessions>/{phase_sequence.csv,position_log.txt}` (overlap).
- Outputs retrieved to Aurora:
  `bearing_balls/els-cas-templates/remaining/{remaining.json,remaining.txt}`
  and `results/overlap_closure_validation/{A2..B4}.json,
  overlap_residual.json`.
- Circular statistics: R ≤ 0.5 for 7/8 sessions, circular sd 66–119°.
- Variance components of mean-profile Ra: total sd 6.9 nm, within-ball
  sd 5.5 nm, between-ball variance 18 nm².
- Overlap-residual check (31 retained revolutions): median absolute
  per-bin difference 25.9 nm (IQR 21.8–42.8 nm, max 127 nm), mean
  per-sweep bias 4.6 nm.

## Local scripts

```bash
.venv/bin/python bearing_balls/els-cas-templates/journal_calculations.py
.venv/bin/python bearing_balls/els-cas-templates/spectral_orders.py
.venv/bin/python bearing_balls/els-cas-templates/transfer_extension_aggregate.py
.venv/bin/python bearing_balls/els-cas-templates/verify_leap_bib.py
```

## Authoritative session-level dataset

- `results/bearing_ball_profile_analysis/balls_summary.csv`
  (variants `*_auto_h8_close`, eight sessions A2–A5 / B1–B4).
- Per-session profiles: `<variant>/profile_analysis.csv`,
  `<variant>/mean_profile.csv`, `<variant>/sweep_closure.csv`.

## Key verified numbers (manuscript vs data)

| Quantity | Value |
|---|---|
| Transfer gain, orders 9–160 | 0.80–1.12 |
| Transfer gain, orders 41–160 | 0.83–1.02 |
| 20 nm injection gains (orders 10, 20, 30) | 0.02–0.82 (cross-term limited) |
| Phase-shift gain change (π/2, orders 15, 30) | ≤ 0.16 |
| Orders 41–160 RMS content (per session) | 6.7–21.9 nm |
| Per-order reproducibility medians (orders 9–40) | 0.63–0.94 |
| Between-session CV of squared filtered roundness | 0.76 (all), 0.37 (ball 2) |
| Equators for ±10 % SE on E[R²] | ≈ 58 (all), ≈ 14 (ball 2) |

## Self-referenced publications

- Kucharski D., Wieczorowski M., Radial image processing for phase
  extraction in rough-surface interferometry, Measurement 248 (2025)
  117102, doi:10.1016/j.measurement.2025.117102.
- Kucharski D., Gradient-sensitive functional descriptors for
  interferometric surface metrology: complementing amplitude-averaging ISO
  parameters, Measurement (2026) 123273,
  doi:10.1016/j.measurement.2026.123273.
