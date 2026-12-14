# Precompute the rbloo vignette. The vignette fits brms models, which cannot
# run when CRAN builds the package, so the code is knitted here and the
# package ships the result (rbloo.Rmd and its figure), which builds without
# brms. It also saves the two rb_loo results to inst/extdata/epilepsy_rb.rds,
# which the examples in ?rb_loo and ?loo_compare.rb_loo load.
#
# Run from the package root after installing the development version of rbloo
# (devtools::install(), so that the vignette uses the current code):
#   Rscript vignettes/precompute.R
# The models are fitted with rstan unless RBLOO_BACKEND is set (e.g. "cmdstanr").
local({
  old <- setwd("vignettes")
  on.exit(setwd(old))
  options(brms.backend = Sys.getenv("RBLOO_BACKEND", "rstan"))
  # knitr::knit() records chunk errors and carries on by default; stop
  # instead, so a failure is reported where it happens.
  knitr::opts_chunk$set(error = FALSE)
  env <- new.env()
  knitr::knit("rbloo.Rmd.orig", "rbloo.Rmd", envir = env)
  dir.create("../inst/extdata", recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(rb1 = env$rb1, rb2 = env$rb2), "../inst/extdata/epilepsy_rb.rds",
          compress = "xz")
})
