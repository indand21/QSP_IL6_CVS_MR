#!/usr/bin/env Rscript
# Full QSP Simulation Script
# Run with: R --vanilla --slave --no-environ -f run_simulation.R

# ---- Load all modules ----
source("qsp_model/qsp_config.R")
source("qsp_model/pkpd_module.R")
source("qsp_model/il6_signaling.R")
source("qsp_model/hepatic_response.R")
source("qsp_model/vascular_plaque.R")
source("qsp_model/qsp_main.R")

cat("\n========================================\n")
cat("  Full QSP Simulation: Tocilizumab\n")
cat("========================================\n")

# ---- Run simulation ----
# Drug: tocilizumab (anti-IL6R mAb)
# Dose: 8 mg/kg IV
# Regimen: Q4W x 3 doses
# Duration: 2016 hours (84 days = 3 dosing intervals)

results <- run_qsp_simulation(
  drug       = "tocilizumab",
  dose_mg_kg = 8,
  regimen    = "Q4W",
  n_doses    = 3,
  t_end      = 2016,
  verbose    = TRUE
)

# ---- Print summary ----
cat("\n=== Simulation Summary ===\n")
cat(sprintf("Timepoints: %d\n", nrow(results$results)))
cat(sprintf("States: %d\n", ncol(results$results) - 1))
cat(sprintf("Dosing times (hours): %s\n", paste(results$dosing_times, collapse = ", ")))

cat("\n=== PK Metrics ===\n")
print(results$metrics$pk)

cat("\n=== Signaling Metrics (final timepoint) ===\n")
print(results$metrics$signaling)

cat("\n=== Hepatic Metrics (final timepoint) ===\n")
print(results$metrics$hepatic)

cat("\n=== Plaque Metrics (final timepoint) ===\n")
print(results$metrics$plaque)

# ---- Print state values at key timepoints ----
cat("\n=== State Values at Key Timepoints ===\n")
key_times <- c(0, 168, 336, 672, 1008, 1344, 1680, 2016)
for (kt in key_times) {
  idx <- which.min(abs(results$results$time - kt))
  if (idx > 0 && idx <= nrow(results$results)) {
    row <- results$results[idx, ]
    cat(sprintf("\nt = %g h:\n", row$time))
    cat(sprintf("  Drug_central = %.4f nM\n", row$Drug_central))
    cat(sprintf("  CRP = %.2f nM (baseline: 20)\n", row$CRP))
    cat(sprintf("  pSTAT3 = %.4f nM\n", row$pSTAT3))
    cat(sprintf("  SOCS3 = %.4f nM\n", row$SOCS3))
    cat(sprintf("  Macrophages = %.1f\n", row$Macrophages))
    cat(sprintf("  Foam_cells = %.1f\n", row$Foam_cells))
    cat(sprintf("  Necrotic_core = %.2f\n", row$Necrotic_core))
    cat(sprintf("  Fibrous_cap = %.1f\n", row$Fibrous_cap))
  }
}

# ---- Save results ----
dir.create("output", showWarnings = FALSE, recursive = TRUE)
saveRDS(results, "output/qsp_simulation_results.rds")
write.csv(results$results, "output/qsp_timeseries.csv", row.names = FALSE)

cat("\n=== Results saved ===\n")
cat("  output/qsp_simulation_results.rds (R object)\n")
cat("  output/qsp_timeseries.csv (CSV)\n")

cat("\nSimulation complete.\n")
