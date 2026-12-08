# Reproduce a paired day-730 Morris screen of the SUMMACTA-fitted model.
source("qsp_model/qsp_config.R")
source("qsp_model/qsp_main.R")
nominal <- readRDS("output/calibrated_parameters.rds")
fit <- readRDS("output/bayesian_calibration.rds")
stopifnot(identical(nominal, fit$calibrated_params))
selected <- c("k_CRP_syn","k_CRP_deg","K_STAT3_CRP","k_stat3_act","k_stat3_deact","k_stat3_base",
              "Emax_TCZ","TCZ_trans_inhibit_factor","IC50_TCZ","CL","k_shed","k_Mac_recruit",
              "beta_crp_MACE","beta_plaque_MACE","beta_ldl_MACE","h0_MACE")
centers <- unlist(nominal[selected])
lo <- 0.8 * centers
hi <- 1.2 * centers
bounded <- c("Emax_TCZ","TCZ_trans_inhibit_factor")
hi[bounded] <- pmin(hi[bounded], 1)
set.seed(20261208)
p <- length(selected)
n_paths <- 8L
paths <- lapply(seq_len(n_paths), function(id) {
  lower <- sample(0:1, p, replace = TRUE)
  direction <- sample(c(-1L,1L), p, replace = TRUE)
  x <- lower + ifelse(direction == -1L, 2L, 0L)
  m <- matrix(NA_real_, p+1L, p, dimnames = list(NULL,selected))
  m[1,] <- x / 3
  for (k in seq_along(order <- sample.int(p))) {
    j <- order[k]
    x[j] <- x[j] + 2L * direction[j]
    m[k+1L,] <- x / 3
  }
  stopifnot(all(m >= 0 & m <= 1), all(rowSums(abs(diff(m)) > 0) == 1),
            all(colSums(abs(diff(m)) > 0) == 1))
  m
})
design <- do.call(rbind, paths)
theta <- sweep(sweep(design, 2, hi-lo, "*"), 2, lo, "+")
metrics <- function(a,b) {
  stopifnot(all(is.finite(as.matrix(a))), all(is.finite(as.matrix(b))),
            identical(a$time,b$time),tail(a$time,1) == 17520)
  auc <- function(d) sum(diff(d$time) * (head(d$CRP,-1)+tail(d$CRP,-1))/2)
  c(crp_auc_reduction_pct = 100*(1-auc(a)/auc(b)),
    mace_difference_pp = 100*tail(a$MACE_cumulative-b$MACE_cumulative,1),
    anc_proxy_1e9_l = 4.5*mean(a$CIS_complex+a$TS_complex)/mean(b$CIS_complex+b$TS_complex))
}
evaluate <- function(x) {
  par <- modifyList(nominal, as.list(x))
  a <- run_qsp_simulation("tocilizumab",8,"Q4W",n_doses=27,t_end=17520,parameters=par,verbose=FALSE)
  b <- run_qsp_simulation(drug=NULL,dose_mg_kg=0,regimen="Q4W",n_doses=0,t_end=17520,parameters=par,verbose=FALSE)
  metrics(a$results,b$results)
}
run_design <- function() {
  root <- getwd()
  workers <- min(10L, max(1L,parallel::detectCores()-2L))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  invisible(parallel::clusterCall(cl,function(root) {
    setwd(root)
    source("qsp_model/qsp_config.R")
    source("qsp_model/qsp_main.R")
    TRUE
  }, root))
  parallel::clusterExport(cl,c("evaluate","metrics","nominal","theta"),envir=.GlobalEnv)
  vals <- parallel::parLapplyLB(cl,seq_len(nrow(theta)),function(i) evaluate(theta[i,]))
  do.call(rbind,vals)
}
message("Screening ",nrow(theta)," paired parameter sets across ",n_paths," trajectories.")
values <- run_design()
stopifnot(all(is.finite(values)))
raw <- data.frame(path=rep(seq_len(n_paths),each=p+1),step=rep(0:p,n_paths),theta,values,check.names=FALSE)
write.csv(raw,"output/chronic_morris_runs.csv",row.names=FALSE)
refs <- readRDS("output/modality_comparison.rds")$individual_results
base <- metrics(refs$tocilizumab$results,refs$placebo$results)
effects <- do.call(rbind,lapply(seq_len(n_paths), function(i) {
  d <- diff(paths[[i]])
  j <- max.col(abs(d),ties.method="first")
  ix <- (i-1)*(p+1) + seq_len(p+1)
  dy <- diff(values[ix,,drop=FALSE])
  data.frame(path=i,parameter=selected[j],dy / d[cbind(seq_len(p),j)],check.names=FALSE)
}))
write.csv(effects,"output/chronic_morris_effects.csv",row.names=FALSE)
summary_rows <- do.call(rbind,lapply(names(base),function(endpoint) {
  s <- do.call(rbind,lapply(selected,function(k) {
    e <- effects[effects$parameter == k,endpoint]
    data.frame(endpoint=endpoint,parameter=k,lower=unname(lo[k]),upper=unname(hi[k]),
               mu=mean(e),mu_star=mean(abs(e)),sigma=sd(e),
               normalized_mu_star_pct=100*mean(abs(e))/abs(base[[endpoint]]),n_paths=n_paths)
  }))
  s <- s[order(-s$mu_star),]
  s$rank <- seq_len(nrow(s))
  s
}))
write.csv(summary_rows,"output/chronic_morris_summary.csv",row.names=FALSE)
print(subset(summary_rows,rank<=3)[,c("endpoint","parameter","mu_star","rank")],row.names=FALSE)
