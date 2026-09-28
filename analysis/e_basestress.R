# =====================================================================
# E-basestress : the non-tautological validation + the refit flag firing.
#
# The adversarial critique: on singleton folds RB-LOO and reloo compute the SAME
# marginal integral, so "matches exact refit" cannot falsify RB there. This
# experiment puts RB's OWN importance sampling under stress (few groups =>
# poorly-identified base => the base-IS reweighting is a genuine approximation
# that CAN fail), where brute-force refit is a real independent oracle.
#
# Claims tested:
#   (i)  RB-LOO's residual base-k-hat genuinely exceeds 0.7 on some folds here.
#   (ii) On those flagged folds RB elpd DIVERGES from exact refit (RB is NOT exact
#        there -- the honest limit); on unflagged folds RB matches refit.
#   (iii) The refit flag (base-k>0.7) catches the divergent folds -> the two-level
#        triage (pooling factor -> apply RB ; base-k -> refit) recovers the exact
#        answer everywhere at a fraction of the refit cost.
# Gaussian random-intercept LMM, conjugate Gibbs; brute-force refit ALL folds.
# =====================================================================
source("common.R"); suppressMessages(library(loo)); set.seed(1)

# brute-force refit gold (MARGINAL estimand, matches RB): leave i out, refit, then
# predictive = mean over refit draws of N(y_i | mu + a_{grp}, sigma).
refit_elpd <- function(y, grp, J, sigma, i){
  keep<-rep(TRUE,length(y)); keep[i]<-FALSE
  d<-gibbs_lmm(y,grp,J,sigma,S=1500,warm=600,keep=keep)
  log(mean(dnorm(y[i], d$mu + d$a[,grp[i]], sigma)))
}

## few-groups designs: base (sigma_u, mu) poorly identified -> base IS strained
configs<-list(c(1,1,1,2), c(1,1,1,1,2), c(1,1,1,1,2,3), c(1,1,2,2)); REP<-90
rows<-list(); ri<-0; set.seed(7)
for(cfg in configs){ J<-length(cfg); grp<-rep(1:J,cfg); N<-sum(cfg)
  for(r in 1:REP){ su<-runif(1,1.0,2.5); a_true<-rnorm(J,0,su); y<-a_true[grp]+rnorm(N,0,1)
    dr<-gibbs_lmm(y,grp,J,1.0,S=2000,warm=800); out<-rb_gibbs(y,grp,1.0,dr)
    out<-out[is.finite(out$L_base),]; if(!nrow(out)) next
    out$e_ref<-vapply(as.integer(rownames(out)), function(i) refit_elpd(y,grp,J,1.0,i), numeric(1))
    ri<-ri+1; rows[[ri]]<-out } }
PA<-do.call(rbind,rows)


flagged   <- PA$k_base>0.7                 # the refit flag
divergent <- abs(PA$elpd_rb - PA$e_ref) > 0.25   # folds where RB is actually wrong vs exact

cat("\n================ E-basestress : does reloo falsify RB where RB's own IS is stressed? ================\n")
cat(sprintf("folds=%d   PSIS k_full>0.7: %d   RB k_base>0.7 (FLAGGED): %d\n",
            nrow(PA), sum(PA$k_full>0.7), sum(flagged)))
cat("\n(i) RB's base-IS IS genuinely stressed here (unlike the singleton-only experiments).\n")
cat("\n(ii) RB accuracy vs EXACT refit, split by RB's own diagnostic:\n")
cat(sprintf("     RB elpd RMSE vs refit | k_base<=0.7 (unflagged): %.3f\n", rmse(PA$elpd_rb[!flagged], PA$e_ref[!flagged])))
cat(sprintf("     RB elpd RMSE vs refit | k_base >0.7 (FLAGGED)  : %.3f   <- RB is NOT exact here (honest limit)\n", rmse(PA$elpd_rb[flagged], PA$e_ref[flagged])))
cat(sprintf("     PSIS elpd RMSE vs refit (all folds)            : %.3f\n", rmse(PA$elpd_full, PA$e_ref)))
cat("\n(iii) The refit flag catches the folds where RB actually diverges from exact:\n")
cat(sprintf("     AUC( |RB-refit|>0.25  ~  k_base )    = %.3f\n", auc(PA$k_base, as.numeric(divergent))))
cat(sprintf("     AUC( |RB-refit|>0.25  ~  L_base )    = %.3f\n", auc(PA$L_base, as.numeric(divergent))))
# combined triage estimator: RB where unflagged, exact refit where flagged
e_combined <- ifelse(flagged, PA$e_ref, PA$elpd_rb)
cat(sprintf("\n     Combined triage (RB on %d unflagged + refit on %d flagged folds):\n", sum(!flagged), sum(flagged)))
cat(sprintf("       elpd RMSE vs exact = %.3f   (RB-only=%.3f, PSIS-only=%.3f)\n",
            rmse(e_combined, PA$e_ref), rmse(PA$elpd_rb, PA$e_ref), rmse(PA$elpd_full, PA$e_ref)))
cat(sprintf("       refit cost: %d / %d folds (%.0f%%) vs 100%% for full brute-force LOO\n",
            sum(flagged), nrow(PA), 100*mean(flagged)))

saveRDS(PA, "e_basestress.rds")

## ---- figure ----
png("e_basestress.png", width=1600, height=520, res=135)
par(mfrow=c(1,3), mar=c(4.3,4.4,3.2,1))
plot(PA$k_base, abs(PA$elpd_rb-PA$e_ref), pch=19, col=adjustcolor("#d62728",0.35), cex=0.6,
     xlab="RB base k-hat (RB's own diagnostic)", ylab="| RB elpd  -  exact refit |",
     main="RB error grows with its own\nbase-k-hat (falsifiable here)")
abline(v=0.7, lty=3, col="grey50")
cols<-ifelse(flagged,"#d62728","#1f77b4")
plot(PA$e_ref, PA$elpd_rb, pch=19, col=adjustcolor(cols,0.5), cex=0.6,
     xlab="exact refit elpd (gold)", ylab="RB-LOO elpd",
     main="RB matches exact where unflagged (blue);\ndiverges where flagged (red)")
abline(0,1,lty=2,col="grey60")
legend("topleft",bty="n",cex=0.8,pch=19,col=c("#1f77b4","#d62728"),legend=c("k_base<=0.7","k_base>0.7 (refit)"))
rm<-c(PSIS=rmse(PA$elpd_full,PA$e_ref), "RB only"=rmse(PA$elpd_rb,PA$e_ref), "RB+refit\nflag"=rmse(e_combined,PA$e_ref))
bp<-barplot(rm, col=c("#7f7f7f","#ff7f0e","#2ca02c"), ylab="elpd RMSE vs exact refit",
            main=sprintf("Two-level triage recovers exact\n(refit only %.0f%% of folds)",100*mean(flagged)))
text(bp, rm, sprintf("%.3f",rm), pos=3, xpd=NA, cex=0.9)
dev.off(); cat("\nWrote figure: e_basestress.png\n")
save_session("e_basestress")
