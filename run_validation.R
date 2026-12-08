# Compare the uncalibrated model against digitized SUMMACTA IV-arm CRP means.
source("qsp_model/qsp_config.R")
source("qsp_model/qsp_main.R")
source("validation/clinical_validation.R")
treated <- run_qsp_simulation(drug = "tocilizumab", dose_mg_kg = 8, regimen = "Q4W",
                              n_doses = 6, t_end = 24 * 168, verbose = FALSE)
comparison <- validate_qsp_model(treated)
write.csv(comparison$summary, "output/validation_report.csv", row.names = FALSE)
plot_summacta_comparison(comparison, "Uncalibrated model and digitized trial means")
print(comparison$summary[, c("week", "observed_reduction_pct", "predicted_reduction_pct")])
