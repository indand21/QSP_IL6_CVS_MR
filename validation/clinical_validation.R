# SUMMACTA IV-arm means digitized from Burmester et al., supplemental figure 6, p. 13.
# https://pmc-oa-opendata.s3.amazonaws.com/PMC3888614.1/annrheumdis-2013-203523-s1.pdf
# At 144 dpi, y = 873.5 corresponds to zero, y = 410 to 3 mg/dL.
# Read the dashed IV triangle centers at baseline and scheduled four-week visits.
summacta_crp_targets <- function(path = "data/processed/summacta_iv_crp.csv") {
  raw <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(identical(as.numeric(raw$week), seq(0, 24, 4)),
            all(raw$nct_id == "NCT01194414"), all(raw$trial == "SUMMACTA"),
            all(raw$arm == "TCZ IV 8 mg/kg Q4W"), all(raw$mean_crp_mg_dl > 0),
            identical(raw$week[raw$role == "calibration"], c(4L, 24L)))
  raw$observed_crp <- 10 * raw$mean_crp_mg_dl
  raw$trial_baseline <- raw$observed_crp[raw$week == 0]
  raw$observed_reduction_pct <- 100 * (1 - raw$observed_crp / raw$trial_baseline)
  raw$time <- raw$week * 168
  raw$source <- "Burmester et al., SUMMACTA, supplemental figure 6 (digitized)"
  raw
}

validate_qsp_model <- function(qsp_results = NULL, placebo_results = NULL,
                               trial_nct = "NCT01194414") {
  if (!identical(trial_nct, "NCT01194414")) stop("This comparison uses the SUMMACTA IV arm.")
  targets <- summacta_crp_targets()
  treated <- qsp_results$results
  if (is.null(treated) || min(treated$time) > 0 || max(treated$time) < max(targets$time))
    stop("A complete tocilizumab simulation from baseline through week 24 is required.")
  crp <- approx(treated$time, treated$CRP, xout = targets$time)$y
  stopifnot(all(is.finite(crp)), all(crp > 0))
  targets$qsp_tcz_crp_raw <- crp * 0.115
  targets$predicted_reduction_pct <- 100 * (1 - crp / crp[1])
  targets$reduction_error_pp <- targets$predicted_reduction_pct - targets$observed_reduction_pct
  targets$predicted_crp_normalized <- targets$trial_baseline * crp / crp[1]
  list(trial_id = trial_nct, arms = unique(targets$arm), summary = targets)
}

plot_summacta_comparison <- function(comparison, model_label) {
  df <- comparison$summary
  plot <- ggplot2::ggplot(df, ggplot2::aes(x = week)) +
    ggplot2::geom_line(ggplot2::aes(y = observed_reduction_pct, colour = "SUMMACTA IV arm")) +
    ggplot2::geom_point(ggplot2::aes(y = observed_reduction_pct, colour = "SUMMACTA IV arm")) +
    ggplot2::geom_line(ggplot2::aes(y = predicted_reduction_pct, colour = "QSP model")) +
    ggplot2::geom_point(ggplot2::aes(y = predicted_reduction_pct, colour = "QSP model"), shape = 17) +
    ggplot2::scale_x_continuous(breaks = df$week) +
    ggplot2::scale_colour_manual(values = c("SUMMACTA IV arm" = "#375e8c", "QSP model" = "#a34d24")) +
    ggplot2::labs(x = "Week", y = "CRP reduction from baseline (%)", colour = NULL,
                  title = "Tocilizumab 8 mg/kg IV every four weeks", subtitle = model_label) +
    ggplot2::theme_classic(base_size = 12) + ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave("figures/clinical_validation_crp.png", plot, width = 7, height = 4.5, dpi = 200)
  invisible(plot)
}
