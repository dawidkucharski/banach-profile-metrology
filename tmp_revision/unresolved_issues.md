# Unresolved issues requiring author confirmation — IMEKO 2027 extended abstract

Updated after the final computational audit (see `FINAL_SCIENTIFIC_AUDIT.md`).
None of these is numerically resolvable from the workspace; each needs either
author confirmation, documentation, or a wording change.

1. **Height-scale calibration 5 % — what does it represent?** The MC uses it
   as a Gaussian standard uncertainty, documented in the code as the agreement
   of an independent ring-flow cross-check (decoded vs image-derived slip
   steps). Confirm that 5 % is a standard uncertainty and not a maximum bound
   (a rectangular bound would give u = 5 %/√3 = 2.89 %). Provide the
   cross-check numbers or reword the paper.

2. **Laser wavelength uncertainty 1 nm at 532 nm.** Confirm from the
   stabilised-laser datasheet. Impact is negligible (0.19 %), so this is a
   documentation item.

3. **Residual closure drift 100 nm/rev.** The observed overlap-closure
   estimates scatter with std ≈ 10.9 µm (IQR 1.76 µm, n = 56 sweeps); the
   100 nm input assumes the fitted linear ramp removes ~99 % of the drift.
   Sensitivity: u_B(mean Ra, A4) = 3.7 / 17.5 / 69.4 nm for 100 / 300 /
   1000 nm/rev. Confirm the 100 nm value or revise the input and re-run the
   budgets.

4. **G16 spherical-form tolerance ≈ 0.4 µm.** Verify against the
   manufacturer's certificate or product specification for the SFERAX
   alumina balls (lot AO2601021). The paper attributes the bound to the
   manufacturer-declared grade.

5. **Physical slip and angular correspondence.** If the image-confirmed
   fringe-displacement events are physical slips, the encoder angle may not
   equal the true ball orientation after the event, affecting revolution
   averaging and the overlap-closure assumption. Not resolvable from the
   current data; consider a dedicated verification or an added limitation
   sentence (the paper already states slip is not independently established).

6. **Latitude of the sampled circumferential locus is not measured.** Each
   re-mount samples a different locus; the between-session scatter therefore
   mixes re-mounting variability with trajectory-to-trajectory profile
   variation. Confirmed wording is in the paper; controlled-trajectory
   experiments are future work.

7. **Session A1 exclusion.** Declared commissioning session and Grubbs
   outlier (G = 2.26) within ball 1; the decision is documented but not
   independently verifiable with four retained sessions per ball.

9. **B3 registration anomaly.** Revolution 5 of B3 is negatively correlated
   with revolutions 2–4 (r ≈ −0.91, −0.72, −0.95) and positively correlated
   after a 180° shift (≈ +0.92, +0.72, +0.95). The Fourier diagnostic
   (`tmp_revision/b3_phase_diagnostic.txt`) does not support a clean
   half-turn: best circular shifts differ across references (≈ −147°,
   +160°, +176°, +112°) and per-order phases do not follow
   c'_k = c_k·e^{ikδ} with a single δ. The manuscript now reports
   "angular misregistration or specimen slip", origin not independently
   established; revisiting the raw images of that sweep is recommended.

10. **Discrimination estimate is protocol-specific.** D₈₀(n=5) varies from
   8 to 18 nm across alternative processing configurations (see the
   supplementary sensitivity table); the 11 nm baseline value must always be
   quoted with its protocol.

8. **Coverage of k = 2.** Verified numerically on the combined Type A ⊕ Type B
   distributions: 90–96 % (mean 94 %) across sessions and descriptors. The
   paper reports these numbers and labels k = 2 conventional. If a nominal
   95 % interval is required, report k = 2.2–2.3 or use Monte Carlo coverage
   intervals; author's choice.

11. **Uniform orientation distribution is a theoretical assumption.** The
    equatorial-spectral identity (Eq. (1) in the revised manuscript) holds
    for uniformly distributed specimen orientations and is stated as an
    idealised great-circle measurement operator; the acquisition campaign
    sampled only a few equators per ball at operator-chosen mountings, and
    the transfer characteristics of the complete processing chain are not
    captured by the closed form. No spherical-form values are inferred.
    Establishing (or relaxing) the orientation model is future work for
    the full journal article.

12. **Optical axis and illumination geometry.** The manuscript now states
    that the interferometer has a horizontal measurement axis illuminating
    the ball at the equatorial plane, consistent with the setup
    photographs (objective beside the ball). The exact beam path and the
    correspondence between the measured surface displacement and the
    radial spherical-form model should be confirmed against the optical
    documentation before final submission.

13. **G16 tolerance source — RESOLVED by removal.** No documentary evidence
    for the 0.4 µm spherical-form bound (lot AO2601021) was found in the
    workspace or on the supplier's aluminium-oxide product page, so the
    numerical tolerance was removed in revision 7; the manuscript retains
    "manufacturer-declared grade G16" and cites the product page. If the
    certificate is located, the value can be reinstated.

14. **Closure-drift input dominates Type B.** The per-input verification
    (`tmp_revision/typeB_contributions.py`) shows the assumed residual
    closure drift (100 nm/rev) contributes ~16.7 nm to mean-RONt Type B
    (vs ~7.9 nm from the 5 % height scale). The 100 nm/rev value is itself
    an author-documented modelling assumption; its dominance should be
    revisited in the journal paper with direct overlap-closure evidence.
