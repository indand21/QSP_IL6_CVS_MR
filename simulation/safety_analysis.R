#' Safety Analysis
#' Computes safety and tolerability proxies from QSP simulation results.
#' @export
run_safety_analysis <- function(qsp_results, placebo_results = NULL, modality = "tocilizumab") {

  if (!exists("qsp_config", envir = globalenv())) {
    source("qsp_model/qsp_config.R", local = FALSE)
  }

  if (is.null(qsp_results) || is.null(qsp_results$results)) {
    stop("qsp_results must contain a 'results' data.frame from run_qsp_simulation().")
  }

  df <- qsp_results$results
  times <- df$time
  duration_days <- (max(times) - min(times)) / 24
  message(sprintf("Safety analysis: %s (%.0f day simulation)", modality, duration_days))

  # ---- 1. Infection Risk (STAT3 below threshold) ----
  stat3_vals <- df$pSTAT3
  stat3_threshold <- 0.01  # Prespecified signaling threshold
  start <- head(stat3_vals, -1)
  end <- tail(stat3_vals, -1)
  fraction_below <- as.numeric(start < stat3_threshold & end < stat3_threshold)
  crossing <- (start < stat3_threshold) != (end < stat3_threshold)
  fraction_below[crossing] <- (stat3_threshold - pmin(start, end)[crossing]) /
    abs(end[crossing] - start[crossing])
  time_below <- sum(diff(times) * fraction_below)
  infection_risk_pct <- time_below / (max(times) - min(times)) * 100

  infection_detail <- list(
    stat3_threshold = stat3_threshold,
    stat3_min = min(stat3_vals, na.rm = TRUE),
    stat3_median = median(stat3_vals, na.rm = TRUE),
    time_below_pct = infection_risk_pct,
    flag = if (infection_risk_pct > 50) "alert" else if (infection_risk_pct > 20) "warning" else "normal"
  )

  # ---- 2. Lipid Shift (mechanistic) ----
  if (all(c("LDL", "HDL", "PCSK9") %in% names(df))) {
    ldl_base <- qsp_config$parameters$LDL_base %||% 100
    hdl_base <- qsp_config$parameters$HDL_base %||% 50
    ldl_final <- df$LDL[nrow(df)]
    hdl_final <- df$HDL[nrow(df)]
    pcsk9_final <- df$PCSK9[nrow(df)]
    pcsk9_base <- qsp_config$parameters$PCSK9_base %||% 1.0

    ldl_change_pct <- (ldl_final - ldl_base) / ldl_base * 100
    hdl_change_pct <- (hdl_final - hdl_base) / hdl_base * 100
    pcsk9_change_pct <- (pcsk9_final - pcsk9_base) / pcsk9_base * 100

    ldl_detail <- list(
      ldl_baseline = ldl_base, ldl_final = ldl_final, ldl_change_pct = ldl_change_pct,
      hdl_baseline = hdl_base, hdl_final = hdl_final, hdl_change_pct = hdl_change_pct,
      pcsk9_baseline = pcsk9_base, pcsk9_final = pcsk9_final, pcsk9_change_pct = pcsk9_change_pct,
      mechanism = "PCSK9-driven (mechanistic)",
      flag = if (abs(ldl_change_pct) > 15) "warning" else "normal"
    )
  } else {
    ldl_detail <- list(ldl_change_pct = 0, hdl_change_pct = 0, mechanism = "not available", flag = "normal")
  }

  # ---- 3. Neutropenia Proxy ----
  # IL-6 drives neutrophil production via G-CSF; IL6R blockade reduces neutrophils
  # Use the RATIO of treated IL-6 signaling vs placebo IL-6 signaling to estimate
  # the fractional change in neutrophil count from baseline.
  il6_signaling_treated <- mean(df$CIS_complex + df$TS_complex, na.rm = TRUE)

  if (!is.null(placebo_results) && !is.null(placebo_results$results)) {
    il6_signaling_placebo <- mean(placebo_results$results$CIS_complex + placebo_results$results$TS_complex, na.rm = TRUE)
  } else {
    il6_signaling_placebo <- (qsp_config$initial_conditions$CIS_complex %||% 0.001) +
                              (qsp_config$initial_conditions$TS_complex %||% 0.005)
  }

  # Neutrophil baseline ~ 4.5 x 10^9/L (normal range 1.5-8.0)
  neutrophil_baseline <- 4.5
  # Neutrophil count scales with IL-6 signaling relative to placebo
  signaling_ratio <- il6_signaling_treated / max(il6_signaling_placebo, 1e-12)
  neutrophil_count <- neutrophil_baseline * signaling_ratio
  neutrophil_count <- max(0, neutrophil_count)

  # CTCAE grading: Grade 1: <LLN-1.5, Grade 2: 1.0-1.5, Grade 3: 0.5-1.0, Grade 4: <0.5
  neutropenia_grade <- if (neutrophil_count < 0.5) 4 else
                        if (neutrophil_count < 1.0) 3 else
                          if (neutrophil_count < 1.5) 2 else 0

  neutrophil_detail <- list(
    il6_signaling_treated = il6_signaling_treated,
    il6_signaling_placebo = il6_signaling_placebo,
    signaling_ratio = signaling_ratio,
    neutrophil_count = neutrophil_count,
    neutrophil_baseline = neutrophil_baseline,
    neutropenia_grade = neutropenia_grade,
    flag = if (neutropenia_grade >= 3) "alert" else if (neutropenia_grade >= 2) "warning" else "normal"
  )

  # ---- 4. Hepatotoxicity Proxy ----
  nfkb_vals <- df$NFkB
  nfkb_baseline <- qsp_config$parameters$NFkB_base %||% 0.1
  nfkb_mean <- mean(nfkb_vals, na.rm = TRUE)
  nfkb_max <- max(nfkb_vals, na.rm = TRUE)

  alt_baseline <- 25
  alt_estimated <- alt_baseline * (nfkb_mean / max(nfkb_baseline, 1e-12))
  alt_max <- alt_baseline * (nfkb_max / max(nfkb_baseline, 1e-12))
  alt_uln <- 40

  hepatotoxicity_flag <- if (alt_max > 2 * alt_uln) "alert" else
                           if (alt_estimated > alt_uln) "warning" else "normal"

  alt_detail <- list(
    nfkb_mean = nfkb_mean, nfkb_max = nfkb_max, nfkb_baseline = nfkb_baseline,
    alt_baseline = alt_baseline, alt_estimated = alt_estimated, alt_max = alt_max,
    alt_uln = alt_uln, alt_fold_uln = alt_max / alt_uln, flag = hepatotoxicity_flag
  )

  # ---- Build summary ----
  flags <- character(0)
  if (infection_detail$flag != "normal") {
    flags <- c(flags, sprintf("%s: pSTAT3 below model threshold for %.2f%% of simulated time",
      toupper(infection_detail$flag), infection_risk_pct))
  }
  if (neutrophil_detail$flag != "normal") {
    flags <- c(flags, sprintf("%s: neutrophil proxy in threshold band %d (%.3f x 10^9/L)",
      toupper(neutrophil_detail$flag), neutropenia_grade, neutrophil_count))
  }
  if (alt_detail$flag != "normal") {
    flags <- c(flags, sprintf("%s: ALT estimated %.0f U/L (ULN: %d)",
      toupper(alt_detail$flag), alt_estimated, alt_uln))
  }
  if (ldl_detail$flag != "normal") {
    flags <- c(flags, sprintf("WARNING: LDL change: %+.1f%%", ldl_detail$ldl_change_pct))
  }

  summary_df <- data.frame(
    domain = c("Infection Risk", "LDL Change", "HDL Change", "Neutrophil Count", "ALT Estimated"),
    value = c(infection_risk_pct, ldl_detail$ldl_change_pct, ldl_detail$hdl_change_pct,
              neutrophil_count, alt_estimated),
    unit = c("% time", "%", "%", "x 10^9/L", "U/L"),
    flag = c(infection_detail$flag, ldl_detail$flag, "normal", neutrophil_detail$flag, alt_detail$flag),
    stringsAsFactors = FALSE)

  if (length(flags) > 0) {
    message("  Prespecified model proxy thresholds:")
    for (f in flags) message("    ", f)
  } else {
    message("  No safety flags raised.")
  }

  list(summary = summary_df, details = list(infection = infection_detail, lipid_shift = ldl_detail,
       neutropenia = neutrophil_detail, hepatotoxicity = alt_detail),
       flags = flags, modality = modality)
}

#' Plot Safety Comparison
#' Benefit-risk scatter: efficacy (AUC CRP reduction) vs safety (neutrophil count).
#' @export
plot_safety_comparison <- function(safety_list, efficacy_list = NULL, save = NULL, plot_dir = "figures") {

  if (!exists("qsp_config", envir = globalenv())) {
    source("qsp_model/qsp_config.R", local = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) { message("  ggplot2 not available"); return(NULL) }

  if (length(safety_list) == 0) return(NULL)

  # Build plot data
  plot_df <- do.call(rbind, lapply(names(safety_list), function(name) {
    safety <- safety_list[[name]]
    crp_red <- if (!is.null(efficacy_list) && name %in% names(efficacy_list)) efficacy_list[[name]] else 0
    neutro_row <- safety$summary[safety$summary$domain == "Neutrophil Count", ]
    neutro_val <- if (nrow(neutro_row) > 0) neutro_row$value else 4.5
    infection_row <- safety$summary[safety$summary$domain == "Infection Risk", ]
    infection_val <- if (nrow(infection_row) > 0) infection_row$value else 0
    alt_row <- safety$summary[safety$summary$domain == "ALT Estimated", ]
    alt_val <- if (nrow(alt_row) > 0) alt_row$value else 25
    n_alerts <- sum(safety$summary$flag == "alert", na.rm = TRUE)
    n_warnings <- sum(safety$summary$flag == "warning", na.rm = TRUE)
    data.frame(modality = name, crp_reduction = crp_red, neutrophil_count = neutro_val,
      infection_risk = infection_val, alt_value = alt_val,
      n_alerts = n_alerts, n_warnings = n_warnings, stringsAsFactors = FALSE)
  }))

  plot_df$point_size <- 3 + plot_df$n_alerts * 2
  plot_df$risk_level <- ifelse(plot_df$n_alerts > 0, "Alert",
    ifelse(plot_df$n_warnings > 0, "Warning", "Normal"))

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = crp_reduction, y = neutrophil_count,
    color = risk_level, size = point_size)) +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::geom_label(ggplot2::aes(label = modality), nudge_x = 1, nudge_y = 0.3,
      size = 3, show.legend = FALSE) +
    ggplot2::geom_hline(yintercept = 1.5, linetype = "dashed", color = "red", linewidth = 0.8) +
    ggplot2::annotate("label", x = 0, y = 1.8, label = "Neutrophil LLN (1.5)",
      size = 3, hjust = 0) +
    ggplot2::scale_color_manual(values = c("Alert" = "#EF4444", "Warning" = "#F59E0B",
      "Normal" = "#22C55E"), name = "Model flag") +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.18))) +
    ggplot2::scale_y_continuous(limits = c(0, 8), breaks = seq(0, 8, 2)) +
    ggplot2::labs(x = "AUC CRP Reduction (%)", y = expression("Neutrophil proxy (" ~ 10^9 ~ "/L)"),
      title = "Modeled CRP response and neutrophil proxy",
      subtitle = "Symbols reflect prespecified model thresholds") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "top")

  if (is.null(save)) save <- qsp_config$output$save_plots %||% TRUE
  if (save) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    ggplot2::ggsave(file.path(plot_dir, "safety_benefit_risk.png"), p, width = 8, height = 5,
      dpi = qsp_config$output$plot_dpi %||% 300)
    message("  Safety plot saved.")
  }
  p
}

`%||%` <- function(a, b) if (is.null(a)) b else a
