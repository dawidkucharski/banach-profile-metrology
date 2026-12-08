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

9. **B3 half-turn event.** Revolution 5 of B3 is consistent with a 180°
   slip of the ball within its mount (correlations flip from about −0.9 to
   +0.9 after a 180° shift). The manuscript reports this as the most
   plausible cause; independent confirmation (e.g. revisiting the raw
   images of that sweep) is recommended.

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
    equatorial-spectral identity (Eq. (3) in the revised manuscript) holds
    for uniformly distributed specimen orientations. The acquisition campaign
    sampled only a few equators per ball at operator-chosen mountings, so the
    assumption is not experimentally established; the manuscript states this
    explicitly and infers no spherical-form values. Establishing (or
    relaxing) the orientation model is future work for the full journal
    article.
