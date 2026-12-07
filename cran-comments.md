## Update

This is an update from 0.3.0 to 0.4.0. It follows 0.3.0 (published
2026-12-04) closely because 0.3.0 had no vignette. This version adds two
vignettes and four new tools for incomplete follow-up: a tipping-point
sensitivity analysis (dp_sensitivity()), competing events in
dp_initiation(), time to discontinuation (dp_discontinuation()), and
inverse-probability weights for missing periods (dp_ipw()). Existing
results are unchanged. See NEWS.md.

## Test environments

* local Windows 11, R 4.6.0
* Ubuntu 24.04, R 4.3.3
* win-builder, R-devel
* R-hub (nold)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Possibly misspelled words in DESCRIPTION: Aalen, Johansen, Kaplan,
  Ratitch, Strona, Wolfowitz, curveball, et, al.

  These are author names, "et al.", and the name of a sampling method
  (curveball trades) in method references, each given with its DOI where
  one exists. They are spelled correctly.

## Reverse dependencies

DecisionDrift (same maintainer) lists decisionpaths in Suggests only and
does not call its functions.
