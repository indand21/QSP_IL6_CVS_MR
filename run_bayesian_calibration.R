#' Run Full-QSP Calibration
#'
#' Fits selected QSP drug-response parameters to SUMMACTA CRP reduction
#' targets using the full QSP simulation model. The default backend is a
#' deterministic MAP fit with MR-informed priors and approximate posterior
#' sampling around the optimum.
#'
#' Run with:
#'   R --vanilla --slave --no-environ -f run_bayesian_calibration.R

source("qsp_model/qsp_config.R", local = FALSE)
source("qsp_model/qsp_main.R", local = FALSE)
source("integration/bayesian_calibration.R", local = FALSE)

dir.create("output", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

mr_priors <- NULL
if (file.exists("output/mr_results.csv")) {
  mr <- read.csv("output/mr_results.csv", stringsAsFactors = FALSE)
  mr_ivw <- mr[grepl("Inverse variance", mr$method, ignore.case = TRUE), ]
  if (nrow(mr_ivw) > 0) {
    mr_priors <- create_mr_priors(
      mr_results = data.frame(
        outcome = mr_ivw$outcome_name,
        beta = mr_ivw$b,
        se = mr_ivw$se,
        stringsAsFactors = FALSE
      ),
      baseline_params = qsp_config$parameters
    )
  }
}

if (is.null(mr_priors) || length(mr_priors) == 0) {
  mr_priors <- create_mr_priors(
    mr_results = data.frame(
      outcome = c("CRP", "Infection"),
      beta = c(0.20, -0.01),
      se = c(0.08, 0.05),
      stringsAsFactors = FALSE
    ),
    baseline_params = qsp_config$parameters
  )
}

calibration_result <- run_bayesian_calibration(
  clinical_data = NULL,
  mr_priors = mr_priors,
  backend = "full_qsp_map",
  run_mcmc = TRUE,
  calibration_params = c("k_stat3_base", "TCZ_trans_inhibit_factor", "Emax_TCZ"),
  n_samples = 1000,
  maxit = 20,
  seed = 20260509
)

source("validation/clinical_validation.R")
targets <- summacta_crp_targets()
all_visits <- .predict_full_qsp_calibration(calibration_result$map, targets, qsp_config$parameters)
comparison <- validate_qsp_model(all_visits$treated)
saveRDS(comparison, "output/clinical_validation.rds")
write.csv(comparison$summary, "output/calibrated_crp_comparison.csv", row.names = FALSE)
plot_summacta_comparison(comparison, "Fitted at weeks 4 and 24; other follow-up visits reserved for comparison")
samples <- calibration_result$posterior_samples[names(calibration_result$map)]
draws <- stack(samples)
p <- ggplot2::ggplot(draws, ggplot2::aes(x = values)) +
  ggplot2::geom_histogram(bins = 30, fill = "#375e8c", colour = "white") +
  ggplot2::facet_wrap(~ ind, scales = "free", ncol = 3) +
  ggplot2::labs(x = "Parameter value", y = "Draws",
                title = "Parameter variation around the selected fit",
                subtitle = "Assumed lognormal variation, clipped to parameter bounds") +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave("figures/posterior_distributions.png", p, width = 8, height = 3.6, dpi = 200)
saveRDS(calibration_result, "output/bayesian_calibration.rds")
saveRDS(calibration_result$calibrated_params, "output/calibrated_parameters.rds")
write.csv(calibration_result$predictions, "output/calibration_predictions.csv", row.names = FALSE)

cat("\nFull-QSP calibration complete.\n")
cat(sprintf("  Backend: %s\n", calibration_result$backend))
cat(sprintf("  RMSE: %.2f percentage points\n",
            calibration_result$diagnostics$rmse_reduction_pct_points))
cat("  MAP estimates:\n")
for (nm in names(calibration_result$map)) {
  cat(sprintf("    %-24s %.6g\n", nm, calibration_result$map[[nm]]))
}
cat("  Saved:\n")
cat("    output/bayesian_calibration.rds\n")
cat("    output/calibrated_parameters.rds\n")
cat("    output/calibration_predictions.csv\n")
