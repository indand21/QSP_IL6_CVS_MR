# Reconstruct tables and figures from the saved two-year trajectories.
source("qsp_model/qsp_config.R")
source("qsp_model/qsp_main.R")
source("simulation/safety_analysis.R")
source("simulation/dose_response.R")
source("simulation/virtual_cohort.R")
qsp_config$parameters <- readRDS("output/calibrated_parameters.rds")
dose_result <- readRDS("output/dose_response.rds")
cohort_result <- readRDS("output/virtual_cohort.rds")
modality_result <- readRDS("output/modality_comparison.rds")
arms <- modality_result$individual_results[c("placebo", "tocilizumab", "ziltivekimab", "sgp130Fc")]
fit <- readRDS("output/bayesian_calibration.rds")
stopifnot(identical(qsp_config$parameters, fit$calibrated_params),
          identical(unique(as.character(fit$predictions$nct_id)), "NCT01194414"))
nominal <- qsp_config$parameters
for (nm in names(arms)) {
  effective <- nominal
  key <- switch(nm, ziltivekimab = "ZIL", sgp130Fc = "SGP", "TCZ")
  effective$IC50_TCZ <- nominal[[paste0("IC50_", key)]]
  effective$Emax_TCZ <- nominal[[paste0("Emax_", key)]]
  stopifnot(isTRUE(all.equal(arms[[nm]]$parameters[names(effective)], effective)),
            ncol(arms[[nm]]$results) == 24, tail(arms[[nm]]$results$time, 1) == 17520)
}
grid <- expand.grid(dose = c(0.1, 1, 4, 8, 12, 16), regimen = c("Q2W", "Q4W"), stringsAsFactors = FALSE)
auc <- function(sim) pracma::trapz(sim$results$time, sim$results$CRP)
near <- function(x, y, tol = 1e-6) stopifnot(all(is.finite(c(x, y))), max(abs(x - y)) < tol)
for (i in seq_len(nrow(grid))) {
  sim <- dose_result$individual_results[[i]]
  stopifnot(isTRUE(all.equal(sim$parameters[names(nominal)], nominal)))
  reg <- grid$regimen[i]
  stats <- subset(dose_result$summary, dose_mg_kg == grid$dose[i] & regimen == reg)
  stopifnot(length(sim$dosing_times) == if (reg == "Q2W") 53L else 27L)
  near(100 * (1 - auc(sim) / auc(dose_result$placebo_results[[reg]])), stats$auc_crp_reduction)
  cmin <- sim$results$Drug_central[sim$results$time == 17472]
  near(cmin / (cmin + sim$parameters$IC50_TCZ), stats$trough_occupancy)
}
tcz_grid <- dose_result$individual_results[[which(grid$dose == 8 & grid$regimen == "Q4W")]]
near(tcz_grid$results$CRP, arms$tocilizumab$results$CRP)
fit_rows <- read.csv("output/calibration_predictions.csv")
near(arms$tocilizumab$results$CRP[match(fit_rows$time, arms$tocilizumab$results$time)],
     fit_rows$qsp_tcz_crp_nM, tol = 1e-3)
subj <- cohort_result$cohort_summary
for (i in seq_len(nrow(subj))) {
  a <- cohort_result$individual_results[[i]]
  b <- cohort_result$placebo_results[[i]]
  near(100 * (1 - auc(a) / auc(b)), subj$auc_crp_reduction[i])
  near(a$results$CRP[1], b$results$CRP[1])
  varied <- names(cohort_result$sampling_distributions)
  fixed <- setdiff(names(nominal), varied)
  stopifnot(isTRUE(all.equal(a$parameters[fixed], nominal[fixed])),
            isTRUE(all.equal(a$parameters[names(nominal)], b$parameters[names(nominal)])))
  near(unlist(a$parameters[varied], use.names = FALSE), as.numeric(subj[i, varied]))
  near(100 * (1 - min(a$results$CRP) / a$results$CRP[1]), subj$max_crp_reduction[i])
}
safety <- lapply(names(arms), function(nm) run_safety_analysis(arms[[nm]], arms$placebo, nm))
names(safety) <- names(arms)
safe_table <- do.call(rbind, lapply(safety, function(x) {
  d <- x$details
  data.frame(modality = x$modality, pstat3_below_0_01_pct = d$infection$time_below_pct,
             ldl_change_pct = d$lipid_shift$ldl_change_pct, hdl_change_pct = d$lipid_shift$hdl_change_pct,
             anc_proxy_1e9_l = d$neutropenia$neutrophil_count, alt_proxy_u_l = d$hepatotoxicity$alt_estimated)
}))
mace <- do.call(rbind, lapply(names(arms), function(nm) {
  sim <- arms[[nm]]
  d <- sim$results
  met <- compute_mace_metrics(d, sim$parameters)
  H <- pracma::trapz(d$time, met$hazard_time_series)
  near(-expm1(-H), tail(d$MACE_cumulative, 1), tol = 0.0001)
  data.frame(modality = nm, risk_730d_pct = 100 * met$P_MACE)
}))
mace$risk_ratio_vs_placebo <- mace$risk_730d_pct / mace$risk_730d_pct[1]
mace$risk_difference_pp <- mace$risk_730d_pct - mace$risk_730d_pct[1]
write.csv(dose_result$summary, "output/dose_response_summary.csv", row.names = FALSE)
write.csv(modality_result$summary, "output/modality_summary.csv", row.names = FALSE)
write.csv(safe_table, "output/safety_summary.csv", row.names = FALSE)
write.csv(mace, "output/chronic_mace.csv", row.names = FALSE)
write.csv(subj, "output/virtual_cohort_summary.csv", row.names = FALSE)
saveRDS(safety, "output/safety_analysis.rds")
# Produce the published panels from the independently checked summaries.
dose_result$occupancy_plot <- .plot_occupancy(dose_result$summary)
cohort_result$crp_plot <- .plot_crp_distribution(cohort_result$population_stats, qsp_config$parameters$CRP_base)
saveRDS(dose_result, "output/dose_response.rds")
saveRDS(cohort_result, "output/virtual_cohort.rds")
names_pretty <- c(placebo = "Untreated", tocilizumab = "Tocilizumab", ziltivekimab = "Ziltivekimab", sgp130Fc = "sgp130Fc")
safe_long <- tidyr::pivot_longer(safe_table, -modality, names_to = "measure", values_to = "value")
measure_names <- c(pstat3_below_0_01_pct = "Time with pSTAT3 below 0.01 (%)",
                   ldl_change_pct = "LDL change at day 730 (%)", hdl_change_pct = "HDL change at day 730 (%)",
                   anc_proxy_1e9_l = "Neutrophil proxy (10^9/L)", alt_proxy_u_l = "ALT proxy (U/L)")
safe_long$measure <- factor(measure_names[safe_long$measure], levels = unname(measure_names))
safe_long$arm <- factor(names_pretty[safe_long$modality], levels = rev(unname(names_pretty)))
p <- ggplot2::ggplot(safe_long, ggplot2::aes(value, arm)) + ggplot2::geom_point(size = 2.7, colour = "#275782") +
  ggplot2::facet_wrap(~ measure, scales = "free_x", ncol = 2) +
  ggplot2::labs(x = NULL, y = NULL, title = "Two-year safety-related model outputs") +
  ggplot2::theme_bw(base_size = 11)
ggplot2::ggsave("figures/safety_benefit_risk.png", p, width = 9, height = 6, dpi = 200)
md <- do.call(rbind, lapply(names(arms), function(nm) {
  d <- arms[[nm]]$results
  data.frame(day = d$time / 24, prob = 100 * d$MACE_cumulative, arm = names_pretty[[nm]])
}))
p <- ggplot2::ggplot(md, ggplot2::aes(day, prob, colour = arm, linetype = arm)) +
  ggplot2::geom_line(linewidth = 0.9) + ggplot2::theme_bw(base_size = 12) +
  ggplot2::labs(x = "Day", y = "Cumulative probability (%)", colour = NULL, linetype = NULL,
                title = "Simulated major adverse cardiovascular events") +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave("figures/mace_cumulative_probability.png", p, width = 8, height = 4.8, dpi = 200)
message("Two-year trajectory checks, tables and figures complete.")
