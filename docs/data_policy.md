# Data and code availability policy

Decided 6 December 2026, applies to the IMEKO 2027 abstract and the planned
full Measurement article.

## Public (GitHub: dawidkucharski/banach-profile-metrology)
- All processing code (`scripts/`, `src/`).
- Manuscript sources and publication PDFs (`IMEKO_2027/`).
- Summary-level numerical results: `balls_summary.csv`,
  `session_variance.json/.pdf`, `power_analysis.json/.pdf`, per-session
  descriptor tables and uncertainty budgets (committed selectively; the
  1.9 GB per-session folders stay local per `.gitignore`).
- Figures and plotting scripts.

## Not public (local only)
- Raw interferogram acquisitions (~40 GB per campaign; AURORA disk,
  `bearing_balls/`, gitignored). Too large for public hosting.
- Raw frames remain available to the authors only.

## On request
- Raw interferograms or derived arrays can be shared with reviewers or
  readers on request (authors' discretion), e.g. via direct transfer.

## Paper statements
- IMEKO 4-page abstract: no data-availability statement required.
- Full Measurement article: data-availability statement will say that code
  and processed results are available on GitHub, and that raw interferograms
  are available from the corresponding author on reasonable request.
