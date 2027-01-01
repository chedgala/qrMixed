## Submission notes

This is a new submission (`qrMixed` 0.1.0). The package implements
likelihood-based quantile regression for linear and nonlinear mixed-effects
models under the zero-quantile generalized hyperbolic (Z-GH) family. The
computational core is written in C99 and uses no external libraries.

## Test environments

* Local: Windows 11 x86_64, R 4.5.0 (Rtools45)
* Win-Builder: R-devel, awaiting result (resubmitted after the last change; to be
  added)

## R CMD check results

Win-Builder R-devel: awaiting result. The previous build gave

1 note

* checking CRAN incoming feasibility ... NOTE

  New submission.

  Possibly misspelled words in DESCRIPTION: ALD, GH, GHST, HD, NIG, SAEM,
  bytecode. These are spelled correctly: the first six are abbreviations of
  distribution and algorithm names (for example, ALD is the asymmetric Laplace
  distribution and SAEM is the stochastic approximation EM algorithm), and
  "bytecode" is a standard computing term.

Local `R CMD check --as-cran`, including the PDF manual and the vignette:

0 errors | 0 warnings | 4 notes

* checking CRAN incoming feasibility ... NOTE

  New submission.

* checking top-level files ... NOTE

  'README.md' and 'NEWS.md' were not checked because 'pandoc' is not installed
  on the local machine.

* checking sizes of PDF files under 'inst/doc' ... NOTE

  GhostScript is not installed on the local machine.

* checking HTML version of manual ... NOTE

  Math rendering was not checked because package 'V8' is not installed on the
  local machine.

The last three notes come from the local setup, not from the package. They do not
appear on Win-Builder.

## Tests

477 expectations passed under `--as-cran`, with no failures or warnings. Four
longer tests are skipped on CRAN with `skip_on_cran()`; the full suite (497
expectations) passes when run locally.

## Downstream dependencies

There are none, as this is a new package.
