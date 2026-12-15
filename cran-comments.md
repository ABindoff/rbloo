## Submission

First submission of rbloo.

## Test environments

* Windows 11, R 4.6.1 (local): `R CMD check --as-cran`
* win-builder, R-devel (2026-12-14 r91093 ucrt): 1 NOTE (below)
* R-hub v2 (GitHub Actions), R-devel: macOS arm64, Status OK (with
  `--run-donttest`, including the brms example).

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.
* Possibly misspelled words in DESCRIPTION: Bindoff, Blackwellised,
  Gabry, Gelman, Pardoe, Rao, Vehtari. These are author names and
  "Rao-Blackwellised", spelled correctly.
* Suggests or Enhances not in mainstream repositories: hcond.
  hcond is submitted to CRAN separately and rbloo should be reviewed after
  it is accepted. It is optional: it provides a faster engine selected with
  `options(rbloo.engine = "rust")`, and every use is guarded by
  `requireNamespace("hcond")`, with tests skipped when it is absent.

## Notes for the reviewer

* The examples in `?rb_loo` and `?loo_compare.rb_loo` run on precomputed
  results in `inst/extdata/epilepsy_rb.rds`; the example that fits a brms
  model is in `\donttest{}` because fitting takes about a minute.
* The vignette is precomputed (`vignettes/precompute.R`), since it fits brms
  models; the shipped `rbloo.Rmd` builds without brms.
* Tests that fit Stan models are skipped on CRAN.
