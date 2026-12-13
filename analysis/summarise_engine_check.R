## Summarise the paired engine check written by RBLOO_ENGINE=both runs
## (see run_engine_check.ps1). Acceptance (PLAN_conditional_engine.md, 2a):
## every rb_loo() call has pointwise elpd differences below 1e-6 nats between
## the R and hcond engines, and no fold changes side of Pareto-k = 0.7.
##
## Usage: Rscript summarise_engine_check.R [engine_check.csv]

args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "engine_check.csv"
if (!file.exists(path)) stop("no engine-check log at ", path,
                             ": did any script call rb_loo() on a non-Gaussian model?")
x <- utils::read.csv(path, stringsAsFactors = FALSE)
x$pass <- !is.na(x$max_abs_elpd) & x$max_abs_elpd < 1e-6 & x$n_crossing_07 == 0

fmt <- function(v) formatC(as.numeric(v), digits = 2, format = "e")
lines <- c("# rbloo engine check: R vs hcond on the same draws", "",
           sprintf("%d rb_loo() calls on non-Gaussian scalar-intercept models, from %s.",
                   nrow(x), paste(unique(x$script), collapse = ", ")), "",
           "| script | family | N | G | S | max abs loglik | max abs elpd | abs total elpd | max abs k-hat | k>0.7 (R / hcond) | crossings | pass |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(x))) with(x[i, ], {
  lines <<- c(lines, sprintf("| %s | %s | %d | %d | %d | %s | %s | %s | %s | %d / %d | %d%s | %s |",
    script, family, N, G, S, fmt(max_abs_loglik), fmt(max_abs_elpd), fmt(abs_elpd_total),
    fmt(max_abs_khat), n_khat_gt07_r, n_khat_gt07_rust, n_crossing_07,
    if (n_crossing_07 > 0) paste0(" (obs ", crossing_obs, ")") else "",
    if (pass) "yes" else "**NO**"))
})
lines <- c(lines, "",
           sprintf("Largest pointwise elpd difference over all calls: %s nats.", fmt(max(x$max_abs_elpd))),
           sprintf("Folds changing side of k = 0.7: %d.", sum(x$n_crossing_07)), "",
           sprintf("**Acceptance %s.**", if (all(x$pass)) "MET" else "NOT MET"))
out <- sub("\\.csv$", "_summary.md", path)
writeLines(lines, out)
cat(paste(lines, collapse = "\n"), "\n")
