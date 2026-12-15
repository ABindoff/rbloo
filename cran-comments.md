## Submission

First submission of rbloo.

## Test environments

* Windows 11, R 4.6.1 (local): `R CMD check --as-cran`
* win-builder, R-devel: <RESULT PENDING>
* R-hub (GitHub Actions): <RESULT PENDING>

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.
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
