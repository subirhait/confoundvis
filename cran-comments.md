## Submission

This is an update of confoundvis (0.4.0 on CRAN) to 0.4.2.

* Fixes the example and test errors reported on the linux-arm64 additional
  checks. At zero confounding the discriminant of the Anderson-Rubin
  quadratic is zero in exact arithmetic; rounding on ARM64 made it slightly
  negative, which gave a missing value. Values within rounding error of zero
  are now treated as zero. A regression test reproduces the case on all
  platforms.
* sens_risk_difference(confounder_effect = "risk_difference") no longer
  reports arm risks, which are not identified under that model (version
  0.4.1, not submitted to CRAN; its changes are included).

## Test environments

* local Windows 11, R 4.6.0
* win-builder (R-devel)

## R CMD check results

0 errors | 0 warnings | 1 note

* The NOTE lists possibly misspelled words in DESCRIPTION: Chernozhukov,
  Psaty, and Kronmal are author names in the references, and confounder is
  a correct technical term.

## Reverse dependencies

causalfrag lists confoundvis in Suggests. No exported function was removed
or changed in its arguments.
