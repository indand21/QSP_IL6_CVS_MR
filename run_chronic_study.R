#!/usr/bin/env Rscript
# Reproduce the two-year scenarios using the saved SUMMACTA fit.
source("qsp_model/qsp_config.R")
source("qsp_model/qsp_main.R")
source("simulation/dose_response.R")
source("simulation/virtual_cohort.R")
source("simulation/modality_comparison.R")
source("simulation/safety_analysis.R")

fit <- readRDS("output/bayesian_calibration.rds")
chronic_params <- readRDS("output/calibrated_parameters.rds")
stopifnot(identical(chronic_params, fit$calibrated_params),
          identical(unique(as.character(fit$predictions$nct_id)), "NCT01194414"),
          identical(sort(as.numeric(fit$predictions$week)), c(4, 24)))
qsp_config$parameters <- chronic_params
horizon <- 730 * 24
check_trajectory <- function(sim) {
  df <- sim$results
  stopifnot(is.data.frame(df), all(is.finite(as.matrix(df))), df$time[1] == 0,
            tail(df$time, 1) == horizon, all(diff(df$time) > 0),
            min(df$CRP) >= 0, all(diff(df$MACE_cumulative) >= -1e-8),
            all(df$MACE_cumulative >= 0 & df$MACE_cumulative <= 1))
}
check_nominal <- function(sim) {
  check_trajectory(sim)
  common <- setdiff(names(chronic_params), c("IC50_TCZ", "Emax_TCZ"))
  stopifnot(isTRUE(all.equal(sim$parameters[common], chronic_params[common], check.attributes = FALSE)))
}
set.seed(20260509)
dose_result <- run_dose_response(t_end = horizon)
stopifnot(nrow(dose_result$summary) == 12L, all(complete.cases(dose_result$summary)))
invisible(lapply(c(dose_result$individual_results, dose_result$placebo_results), check_nominal))
saveRDS(dose_result, "output/dose_response.rds")
cohort_result <- run_virtual_cohort(n = 10, t_end = horizon, seed = 20260509)
stopifnot(cohort_result$n_success == 10L, cohort_result$n_failed == 0L,
          all(complete.cases(cohort_result$cohort_summary)))
invisible(lapply(c(cohort_result$individual_results, cohort_result$placebo_results), check_trajectory))
saveRDS(cohort_result, "output/virtual_cohort.rds")
modality_result <- run_modality_comparison(t_end = horizon)
stopifnot(length(modality_result$individual_results) == 4L, all(complete.cases(modality_result$summary)))
invisible(lapply(modality_result$individual_results, check_nominal))
saveRDS(modality_result, "output/modality_comparison.rds")
source("simulation/report_chronic.R")
