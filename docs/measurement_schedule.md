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
| 8 | #2 | B4 | **last one — worth one night for balance** |
| 9 | #1 | A5 | recommended after B4 — balances the design to 4×4 |

Analysis set: A2–A4 vs B1–B3 (3×3, balanced) → after B4/A5: A2–A5 vs B1–B4 (4×4).

## Publication plan (decided 2 Dec 2026)

1. **IMEKO World Congress 2027** — extended abstract submitted from the current
   draft (`IMEKO_2027/banach_balls_imeko.tex`), preliminary results (6 sessions,
   A1 excluded as commissioning). If B4/A5 are measured before the submission
   deadline, they are added; otherwise the 3×3 set stands and the ongoing 4×4
   design is mentioned as planned work.
2. **Full article (Measurement)** — later, as a substantially extended version
   citing the IMEKO paper. Adds: balanced 4×4 design; WLI Optiva comparison on
   an equator sample (distributional comparison, no marked equator — the ball is
   not marked and each mount samples a random great circle); height-scale
   validation and Type B refinement from the WLI; optionally a wider within-lot
   sample. No deliberate-defect experiment: Banach-descriptor defect sensitivity
   is already established in kucharski2026gradient and is cited, not
   re-demonstrated.
