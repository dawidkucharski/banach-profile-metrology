# Unresolved issues — IMEKO 2027 extended abstract

Items that the analysis cannot settle with the available data and that
require experimental confirmation or reviewer attention. None of these is
expected to be a fatal submission blocker; they are stated here for
transparency and to guide future work.

1. **Latitude of the sampled circle is not measured.** Each re-mount yields a
   circumferential locus whose latitude is set by optical alignment, but the
   latitude is not measured. The between-session scatter is therefore an
   upper-bound-style mixture of re-mounting variability and
   trajectory-to-trajectory profile variation. Controlled trajectories would
   separate the two.

2. **Harmonic removal n = 2…8 may absorb genuine form content.** The removed
   orbit-shape harmonics are dominated by the mount orbit, but any real
   low-order circumferential content of the ball is removed with them.
   Injection tests show order-6 synthetic structure is fully removed and
   order-12 passes; genuine form components near orders 2–8 are not
   recoverable from this data.

3. **Origin of the one permanent frame failure is not fully excluded.** Slip
   of the ball on its mount is the most plausible explanation; alternative
   origins (e.g. temporary tracking loss) cannot be ruled out for individual
   events.

4. **Session A1 exclusion.** A1 is excluded as a declared commissioning
   session and as a Grubbs outlier (G = 2.26) within ball 1. With only four
   retained sessions per ball, the exclusion decision itself is not
   independently verifiable; reporting it transparently is the chosen remedy.

5. **Two-ball sample.** The discrimination capability (D80 = 11 nm at
   n = 5) is a statistical projection from two balls and four sessions per
   ball; the between-ball difference (9 nm, p = 0.062) is not significant at
   the 5 % level. More balls and sessions would firm up the estimate.

6. **Spline filter is not the ISO Gaussian 50-UPR filter.** The 20-dof
   spline low-pass filter matches the processing of the reference objects in
   the published work but is not the ISO 12181 Gaussian 50-UPR filter, so the
   RONt/RONq values are not directly comparable to standard roundness
   certificates (stated in the paper).

7. **Full GUM compliance not claimed.** The budget follows the GUM structure
   with Supplement 1 Monte Carlo propagation, but between-session components
   are treated separately as intermediate precision (ISO 5725) rather than
   inside a single complete budget, and metrological traceability of the
   height scale is not formally established.

8. **Coverage interval claim is numerical, not analytical.** The k = 2
   interval contains 95–98 % of the propagated MC distributions for the
   present inputs; this does not constitute a formal analytical coverage
   statement under non-Gaussian output distributions.

9. **Failed-run accounting.** Any sessions or frames rejected beyond A1 and
   the documented per-sweep exclusions should be confirmed against the
   campaign logs before submission.
