# Reconstruct every elementary effect from the simulated trajectories before plotting.
runs <- read.csv("output/chronic_morris_runs.csv")
effects <- read.csv("output/chronic_morris_effects.csv")
stats <- read.csv("output/chronic_morris_summary.csv")
inputs <- unique(stats$parameter)
endpoints <- unique(stats$endpoint)
stopifnot(length(inputs) == 16, length(endpoints) == 3, nrow(runs) == 136,
          nrow(effects) == 128, nrow(stats) == 48, all(stats$n_paths == 8))
for (path in unique(runs$path)) {
  rows <- runs[runs$path == path, ]
  stopifnot(all(rows$step == 0:16))
  dx <- diff(as.matrix(rows[, inputs]))
  stopifnot(all(rowSums(dx != 0) == 1), all(colSums(dx != 0) == 1))
  for (j in seq_len(nrow(dx))) {
    k <- inputs[dx[j, ] != 0]
    lim <- stats[stats$parameter == k, ][1, ]
    delta <- dx[j, k] / (lim$upper - lim$lower)
    stopifnot(abs(abs(delta) - 2/3) < 1e-10)
    observed <- as.numeric(effects[effects$path == path & effects$parameter == k, endpoints])
    expected <- as.numeric(rows[j + 1, endpoints] - rows[j, endpoints]) / delta
    stopifnot(max(abs(expected - observed)) < 1e-9)
  }
}
for (i in seq_len(nrow(stats))) {
  s <- stats[i, ]
  v <- effects[effects$parameter == s$parameter, s$endpoint]
  group <- stats[stats$endpoint == s$endpoint, ]
  stopifnot(abs(mean(v) - s$mu) < 1e-10, abs(sd(v) - s$sigma) < 1e-10,
            abs(mean(abs(v)) - s$mu_star) < 1e-10, rank(-group$mu_star, ties.method="first")[group$parameter == s$parameter] == s$rank)
}
bench <- read.csv("output/external_benchmarks.csv")
stopifnot(nrow(bench) == 14, all(is.finite(bench$model)),
          max(abs(bench$model - bench$observed - bench$error_model_minus_observed)) < 1e-8)
mr <- read.csv("output/mr_source_audit.csv")
cached <- subset(mr, role == "cache")
original <- subset(mr, role == "original outcome source")
stopifnot(nrow(cached) == 8, nrow(original) == 8, !anyDuplicated(original$outcome),
          !anyDuplicated(cached$outcome), setequal(cached$outcome, original$outcome),
          all(mr$n_snp == 3), sum(mr$source == "GLGC 2021 EUR") == 3)
matched <- match(original$outcome, cached$outcome)
stopifnot(max(abs(original$b - cached$b[matched])) < 1e-8,
          max(abs(original$se - cached$se[matched])) < 1e-8)
labels <- c(k_stat3_base="Basal STAT3 production", k_stat3_act="STAT3 activation",
            Emax_TCZ="Maximum tocilizumab effect", k_stat3_deact="STAT3 deactivation",
            k_CRP_syn="CRP synthesis", k_CRP_deg="CRP degradation", K_STAT3_CRP="CRP activation threshold",
            k_Mac_recruit="Macrophage recruitment", beta_crp_MACE="CRP hazard coefficient",
            beta_plaque_MACE="Plaque hazard coefficient", beta_ldl_MACE="LDL hazard coefficient",
            h0_MACE="Baseline event hazard", TCZ_trans_inhibit_factor="Trans-signaling inhibition",
            CL="Drug clearance", IC50_TCZ="Half-maximal drug concentration", k_shed="Receptor shedding")
panels <- c(crp_auc_reduction_pct="Cumulative CRP reduction (percentage points)",
            mace_difference_pp="Treated minus untreated MACE risk (percentage points)",
            anc_proxy_1e9_l="Neutrophil proxy (10^9/L)")
png("figures/morris_screening.png", width=1680, height=1630, res=220)
par(mfrow=c(3, 1), mar=c(2.3, 11.5, 2.1, 1.5), mgp=c(1.2, .35, 0), tcl=-.2,
    family="sans", cex=.92, las=1)
for (endpoint in names(panels)) {
  d <- stats[stats$endpoint == endpoint & stats$rank <= 4, ]
  stopifnot(nrow(d) == 4, all(d$endpoint == endpoint), setequal(d$rank, 1:4))
  d <- d[order(d$rank, decreasing=TRUE), ]
  barplot(d$mu_star, names.arg=unname(labels[d$parameter]), horiz=TRUE,
          border=NA, col="#20677a", cex.names=.88, axes=FALSE, xlim=c(0, max(d$mu_star)*1.1))
  axis(1, cex.axis=.85, col="#76818b")
  title(main=panels[[endpoint]], cex.main=1.02, adj=0)
}
invisible(dev.off())
cat("Verified 384 signed elementary effects, 48 rankings, 14 benchmark comparisons and all eight source-verified IVW estimates.\n")
