# =====================================================================
# Replicated logistic GLMM (Table 1 logistic row): C1 / C2 / H5 with MCSE.
# brms fits (rstan backend, compiled once and updated per replicate); RB-LOO
# and the structural leverage from the package call rb_loo(fit); gold =
# an exact refit of every k > 0.7 fold (gold_brms: the held-out
# random effect integrated on each refit draw, not sampled) on the first RELOO_REPS
# replicates. (project: fibr_sbc)
#
# Until rbloo 0.2.0 this script used rstanarm and a private copy of the
# estimator (fixed +/-10 grid, r_eff = 1 for RB-LOO but the real chain ids
# for PSIS-LOO). It now shares the package's engine and r_eff convention.
# REPLICATE_REPS / REPLICATE_RELOO_REPS override the replicate counts.
# =====================================================================
source("common.R")
suppressMessages({library(brms); library(loo)})
options(mc.cores=4); set.seed(20)

REPS<-as.integer(Sys.getenv("REPLICATE_REPS","25"))
RELOO_REPS<-as.integer(Sys.getenv("REPLICATE_RELOO_REPS","10"))
c1_rho<-c1_auc<-cured<-mkf<-mkr<-rep(NA,REPS)
poolfold<-list(); acc<-list()
for(r in 1:REPS){
  set.seed(100+r); J<-50; nj<-sample(c(1,1,1,2,2,3),J,replace=TRUE); N<-sum(nj); g<-rep(1:J,nj)
  b<-rnorm(J,0,2.0); y<-rbinom(N,1,plogis(-0.2+b[g])); dat<-data.frame(y=y,g=factor(g))
  fit <- if (r == 1) {
    fit0 <- suppressWarnings(brm(y~1+(1|g), data=dat, family=bernoulli(), chains=4,
              iter=1000, refresh=0, seed=100+r, backend="rstan",
              save_pars=save_pars(all=TRUE), control=list(adapt_delta=0.95)))
    fit0
  } else suppressWarnings(update(fit0, newdata=dat, recompile=FALSE, refresh=0, seed=100+r))
  rbo<-rb_loo(fit)
  o<-list(h_struct=rbo$structural_leverage, k_full=rbo$diagnostics$pareto_k_full,
          k_rb=rbo$diagnostics$pareto_k, e_full=rbo$pointwise$elpd_full,
          e_rb=rbo$pointwise$elpd_rb)
  bad<-o$k_full>0.7
  c1_rho[r]<-sp(o$h_struct,o$k_full); c1_auc[r]<-auc(o$h_struct,as.numeric(bad))
  cured[r]<-if(any(bad)) mean(o$k_rb[bad]<0.7) else NA
  mkf[r]<-mean(o$k_full); mkr[r]<-mean(o$k_rb)
  poolfold[[r]]<-data.frame(h_struct=o$h_struct,k_full=o$k_full,k_rb=o$k_rb)
  if(r<=RELOO_REPS){ hi<-which(o$k_full>0.7)
    if(length(hi)) acc[[r]]<-data.frame(e_full=o$e_full[hi],e_rb=o$e_rb[hi],
                                        e_gold=gold_brms(fit,hi,seed=1000*r)) }
  cat(sprintf("  rep %2d/%d: k>0.7=%d  C1 rho=%.2f auc=%.2f  cured=%.0f%%\n",
              r,REPS,sum(bad),c1_rho[r],c1_auc[r],100*cured[r]))
}
PF<-do.call(rbind,poolfold); AC<-do.call(rbind,acc)

cat("\n================ REPLICATED GLMM (mean +/- MCSE over replicates) ================\n")
r1<-mc(c1_rho); a1<-mc(c1_auc); cu<-mc(cured)
cat(sprintf("C1  Spearman(leverage,k_full) = %.3f +/- %.3f   |  AUC(k>0.7) = %.3f +/- %.3f\n", r1[1],r1[2],a1[1],a1[2]))
cat(sprintf("    pooled over %d folds: Spearman=%.3f  AUC=%.3f\n", nrow(PF), sp(PF$h_struct,PF$k_full), auc(PF$h_struct,as.numeric(PF$k_full>0.7))))
cat(sprintf("C2  cured fraction = %.1f%% +/- %.1f%%   (mean k_full %.2f -> k_rb %.2f)\n", 100*cu[1],100*cu[2], mean(mkf), mean(mkr)))
cat(sprintf("    pooled: %d folds with k_full>0.7 ; %d still >0.7 after RB\n", sum(PF$k_full>0.7), sum(PF$k_rb>0.7)))
cat(sprintf("H5  accuracy vs exact-refit gold (%d refit reps, %d high-k folds): RB RMSE=%.3f  PSIS RMSE=%.3f\n",
            RELOO_REPS, nrow(AC), rmse(AC$e_rb,AC$e_gold), rmse(AC$e_full,AC$e_gold)))
saveRDS(list(c1_rho=c1_rho,c1_auc=c1_auc,cured=cured,mkf=mkf,mkr=mkr,PF=PF,AC=AC),"replicate_glmm.rds")
save_session("replicate_glmm")

png("replicate_glmm.png",width=1550,height=520,res=135)
par(mfrow=c(1,3),mar=c(4.2,4.3,3,1))
plot(PF$h_struct,PF$k_full,pch=19,col=adjustcolor("#333333",0.2),cex=0.5,xlab="structural leverage (a-priori)",ylab="PSIS-LOO k-hat",
     main=sprintf("C1 (pooled %d folds)\nAUC=%.2f",nrow(PF),auc(PF$h_struct,as.numeric(PF$k_full>0.7))));abline(h=0.7,lty=3,col="red")
plot(PF$k_full,PF$k_rb,pch=19,col=adjustcolor("#2ca02c",0.2),cex=0.5,xlab="k-hat full",ylab="k-hat RB",main="C2: RB cures (pooled)");abline(0,1,lty=2,col="grey60");abline(h=0.7,v=0.7,lty=3,col="grey70")
plot(AC$e_gold,AC$e_rb,pch=19,col="#1f77b4",cex=0.7,xlab="exact refit elpd (gold)",ylab="LOO elpd",main=sprintf("H5 accuracy\nRB RMSE=%.3f PSIS=%.3f",rmse(AC$e_rb,AC$e_gold),rmse(AC$e_full,AC$e_gold)))
points(AC$e_gold,AC$e_full,pch=1,col="#d62728",cex=0.7);abline(0,1,lty=2,col="grey60");legend("topleft",bty="n",cex=0.85,pch=c(19,1),col=c("#1f77b4","#d62728"),legend=c("RB-LOO","PSIS-LOO"))
dev.off();cat("\nWrote figure: replicate_glmm.png\n")
