# =====================================================================
# E-Sscaling : accuracy vs number of posterior draws S.
# The "efficient" claim, made concrete: on the failing folds, RB-LOO's weights
# have finite variance so its elpd converges fast in S, while PSIS-LOO's
# heavy-tailed weights leave it noisy and biased -- needing far more draws and
# never fully catching up. Gaussian random-intercept LMM (conjugate Gibbs); the
# per-fold estimator is subsampled from one long chain so the only thing varying
# is S. Gold = high-precision brute-force refit.
# =====================================================================
source("common.R"); suppressMessages(library(loo)); set.seed(1)

# per-fold PSIS-LOO and RB-LOO elpd from a draws subset (package engine).
# This experiment keeps every draw (thin = 1) and warms up for 1500 iterations.
elpds <- function(y, grp, sigma, dr) {
  o <- rb_gibbs(y, grp, sigma, dr)
  list(k=o$k_full, e_full=o$elpd_full, e_rb=o$elpd_rb)
}
refit_gold <- function(y, grp, J, sigma, i){
  keep<-rep(TRUE,length(y)); keep[i]<-FALSE
  d<-gibbs_lmm(y,grp,J,sigma,S=6000,warm=1500,keep=keep,thin=1)
  log(mean(dnorm(y[i], d$mu + d$a[,grp[i]], sigma)))
}

n_j<-c(1,1,1,1,2,2,3,5,8); J<-length(n_j); N<-sum(n_j); grp<-rep(1:J,n_j)
sigma<-1.0; su_true<-1.4; S_max<-8000; S_grid<-c(250,500,1000,2000,4000,8000)
REPS<-12
err_ps<-err_rb<-matrix(0,length(S_grid),0)   # cols = folds pooled across reps (high-k)
set.seed(50)
for(r in 1:REPS){
  a_true<-rnorm(J,0,su_true); y<-a_true[grp]+rnorm(N,0,sigma)
  dr<-gibbs_lmm(y,grp,J,sigma,S=S_max,warm=1500,thin=1)
  ref<-elpds(y,grp,sigma,dr)                      # full-S reference to pick high-k folds
  hi<-which(ref$k>0.7); if(!length(hi)) next
  gold<-vapply(hi, function(i) refit_gold(y,grp,J,sigma,i), numeric(1))
  Ep<-Er<-matrix(NA,length(S_grid),length(hi))
  for(si in seq_along(S_grid)){ S<-S_grid[si]
    drs<-list(mu=dr$mu[1:S], su=dr$su[1:S], a=dr$a[1:S,,drop=FALSE], J=J)
    e<-elpds(y,grp,sigma,drs)
    Ep[si,]<-e$e_full[hi]-gold; Er[si,]<-e$e_rb[hi]-gold }
  err_ps<-cbind(err_ps,Ep); err_rb<-cbind(err_rb,Er)
  cat(sprintf("  rep %2d/%d : %d high-k folds (cumulative %d)\n", r,REPS,length(hi),ncol(err_ps)))
}
rmse_ps<-sqrt(rowMeans(err_ps^2)); rmse_rb<-sqrt(rowMeans(err_rb^2))
cat("\n================ E-Sscaling : elpd RMSE vs refit on high-k folds ================\n")
cat(sprintf("  pooled high-k folds: %d\n", ncol(err_ps)))
for(si in seq_along(S_grid)) cat(sprintf("  S=%5d :  PSIS-LOO RMSE=%.3f   RB-LOO RMSE=%.3f\n", S_grid[si], rmse_ps[si], rmse_rb[si]))
saveRDS(list(S_grid=S_grid, rmse_ps=rmse_ps, rmse_rb=rmse_rb, err_ps=err_ps, err_rb=err_rb), "s_scaling.rds")

png("s_scaling.png", width=900, height=560, res=135)
par(mar=c(4.6,4.6,3,1))
yl<-range(c(rmse_ps,rmse_rb)); plot(S_grid, rmse_ps, type="b", pch=1, col="#d62728", lwd=2, log="x",
     ylim=yl, xlab="posterior draws S (log scale)", ylab="elpd RMSE vs exact refit (high-k folds)",
     main="RB-LOO is accurate at small S;\nPSIS-LOO needs more draws and plateaus above it")
lines(S_grid, rmse_rb, type="b", pch=19, col="#1f77b4", lwd=2)
legend("topright", bty="n", pch=c(1,19), col=c("#d62728","#1f77b4"), lwd=2, legend=c("PSIS-LOO","RB-LOO"))
dev.off(); cat("\nWrote figure: s_scaling.png\n")
save_session("s_scaling")
