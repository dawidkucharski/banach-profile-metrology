# Revision log — IMEKO 2027 extended abstract

Every substantive change made to `IMEKO_2027/banach_balls_imeko.tex` during the
critical revision. Layout-only changes (trimming to 4 pages) are listed at the end.

## Scientific and editorial changes

1. **Title** — changed to "Interferometric characterisation of ceramic bearing
   balls: measurement uncertainty and discrimination capability" (focus on
   uncertainty and discrimination rather than a general performance claim).

2. **Measurand** — a measurand definition was added: the descriptor values of
   the processed residual circumferential profile, defined by the procedure;
   explicitly stated as *not* unrestricted roundness or spherical-form
   assessments (with VIM citation).

3. **Geometry wording** — replaced any "great circle" implication with: every
   session samples a slightly different circumferential locus on the sphere,
   whose latitude is set by the optical alignment; the between-session
   precision therefore includes circumferential-trajectory variation.

4. **Failed-frame statement reconciled** — "one frame failed permanently
   (~0.0001 % of 1 120 000 frames)"; slip of the ball on its mount is the
   most plausible explanation, but alternative origins cannot be fully
   excluded for individual events.

5. **GUM compliance softened** — the budget follows the structure of the GUM
   with Monte Carlo propagation per Supplement 1; full GUM compliance and
   metrological traceability are not claimed.

6. **Citations added** — ISO 5725 (intermediate precision) and VIM (measurand).

7. **Monte Carlo size** — budgets recomputed with M = 10 000 trials
   (standard error of u_B below 1 %).

8. **Coverage statement** — numerically the k = 2 interval contains 95–98 %
   of the propagated distributions (verified on the MC samples).

9. **Cross-session uncertainty range** — U95(Ra) = 11–106 nm across the eight
   sessions, median 20 nm.

10. **Two-revolution Type A fix** — session A2 has only 2 kept revolutions;
    the LOO jackknife is undefined there, so Type A uses the half-range of the
    two per-revolution values (u_A = 11.11 nm for mean Ra). Implemented in
    `scripts/recompute_bearing_ball_subset.py`.

11. **Statistics paragraph** — added the 95 % CI of the difference (−0.6 to
    18 nm), Welch p = 0.081, exact permutation p = 0.057, exact noncentral-t
    D80 = 13 nm (closed form 12.9 nm), and the 95 % CI of the between-session
    scatter (3.5 to 12 nm).

12. **Sensitivity-stability sentence** — slip-rejection thresholds 30–90 leave
    A4 descriptors unchanged; spline dof 10–80 has no measurable effect;
    harmonic order and closure correction matter strongly (835→161 nm RONt;
    pooled RONt 424 vs 538 nm).

13. **Abstract** — streamlined to the measurable claims (uncertainty and
    discrimination capability).

## Figure changes

14. **Fig. 3 (now Fig. 3 in the compiled paper)** — the polar view was
    replaced by a two-panel harmonics figure (LSC-only vs after removal of
    n = 2…8) with in-panel RONt/RONq/Ra annotations.

15. **Fig. 2 (uncertainty)** — Type A/Type B bars plus kept-revolution
    profiles; heights reduced (4.6×4.2 in).

16. **Fig. 4 (sessions)** — 8-session scatter panels with per-ball means;
    height reduced (13.6×3.2 in).

17. **Fig. 1 (setup)** — both photos retained at reduced height (2.8 cm);
    caption shortened. The figure remains a double-column (`figure*`) float;
    in two-column mode it can only appear at the top of a page (top of
    page 2).

## Layout trims (to satisfy the 4-page limit; no template changes)

- Abstract shortened (commissioning-session clause, "of the same order as
  the within-session terms" clause, precision wording).
- Introduction: Banach descriptor enumeration folded into the processing
  chain; research question wording compressed.
- Synchronisation paragraph compressed.
- Processing item 1 compressed (continuity gate wording, frame-count clause).
- Descriptor paragraph: duplicated Banach enumeration merged.
- Uncertainty section: between-session budget sentences merged.
- Findings: redundant clauses removed.
- Descriptor-families paragraph: closing sentence removed (covered in the
  processing chain).
- Table II caption shortened.
- No modifications to `imeko_wc.cls`; bibliography typeset by the official
  class (the class does not provide a smaller bibliography size).

## Verification

- `pdflatex` twice, 0 errors, `Output written on banach_balls_imeko.pdf
  (4 pages, 1350061 bytes)`.
- All four pages visually inspected (rendered PNGs).
