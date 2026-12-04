# Bearing-ball measurement schedule (two-ball alternating design)

Updated 2 December 2026. A1 is commissioning and excluded from the formal
repeatability analysis (see IMEKO_2027 abstract). Each re-mount lets the ball
settle with a new, effectively random rotation axis, so every session samples
a different great circle of the sphere. This is intentional: the ball is
certified G16, equator-to-equator differences are small, and the reported
re-mount repeatability therefore includes the (small) profile-sampling
component. The paper states this explicitly.

| Night | Ball | Session | Status |
|-------|------|---------|--------|
| 1 | #1 | A1 | done (15–16 Nov) — **commissioning, excluded** |
| 2 | #2 | B1 | done (20 Nov) |
| 3 | #1 | A2 | done (21 Nov) |
| 4 | #2 | B2 | done (24 Nov) |
| 5 | #1 | A3 | done (26 Nov) |
| 6 | #2 | B3 | done (29–30 Nov) |
| 7 | #1 | A4 | done (30 Nov – 2 Dec) |
| 8 | #2 | B4 | done (3–4 Dec) — auto-drop sweeps [0, 6], 5 kept |
| 9 | #1 | A5 | recommended — balances the excl-A1 set to 4×4 and re-tests the p=0.04 verdict |

Analysis sets: incl A1 → 4×4 balanced (8 sessions); excl A1 → 3×4 (A5 makes it 4×4).

## Publication plan (decided 2 Dec 2026)

1. **IMEKO World Congress 2027** — extended abstract submitted from the current
   draft (`IMEKO_2027/banach_balls_imeko.tex`), eight sessions (4×4 incl. A1;
   A1 excluded as commissioning in the sensitivity analysis). B4 included; A5
   optional if measured before the submission deadline.
2. **Full article (Measurement)** — later, as a substantially extended version
   citing the IMEKO paper. Adds: balanced 4×4 design; WLI Optiva comparison on
   an equator sample (distributional comparison, no marked equator — the ball is
   not marked and each mount samples a random great circle); height-scale
   validation and Type B refinement from the WLI; optionally a wider within-lot
   sample. No deliberate-defect experiment: Banach-descriptor defect sensitivity
   is already established in kucharski2026gradient and is cited, not
   re-demonstrated.
