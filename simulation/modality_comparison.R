#' Modality Comparison Simulation
#' @export
run_modality_comparison <- function(drug_list = NULL, dose_mg_kg = 8, regimen = "Q4W",
                                     t_end = 2016, n_doses = NULL, verbose = TRUE) {

  if (!exists("qsp_config", envir = globalenv())) {
    source("qsp_model/qsp_config.R", local = FALSE)
  }
  if (!exists("run_qsp_simulation", envir = globalenv())) {
    source("qsp_model/qsp_main.R", local = FALSE)
  }

  if (is.null(drug_list)) {
    drug_list <- list(
      tocilizumab = list(drug = "tocilizumab", label = "Anti-IL6R (Tocilizumab)"),
      ziltivekimab = list(drug = "ziltivekimab", label = "Anti-IL-6 (Ziltivekimab)"),
      sgp130Fc = list(drug = "sgp130Fc", label = "Trans-selective (sgp130Fc)"),
      placebo = list(drug = NULL, label = "Placebo"))
  }

  regimen_intervals <- c(QW = 168, Q2W = 336, Q4W = 672, Q12W = 2016, QD = 24)
  base_params <- qsp_config$parameters
  if (is.null(n_doses)) {
    interval <- regimen_intervals[regimen] %||% 672
    n_doses <- max(1L, ceiling(t_end / interval))
  }

  if (verbose) {
    message(sprintf("Modality comparison: dose = %d mg/kg, regimen = %s", dose_mg_kg, regimen))
  }

  # ---- Placebo ----
  if (verbose) message("  Running placebo...")
  plc <- tryCatch(run_qsp_simulation(
    drug = NULL, dose_mg_kg = 0, regimen = regimen,
    n_doses = n_doses, t_end = t_end, parameters = base_params, verbose = FALSE), error = function(e) NULL)
  if (is.null(plc) || is.null(plc$results)) { message("  Placebo failed"); return(NULL) }

  plc_auc <- trapz(plc$results$time, plc$results$CRP)
  plc_il6_s <- mean(plc$results$IL6_sIL6R, na.rm = TRUE)
  plc_im <- mean(plc$results$IL6_mIL6R, na.rm = TRUE)
  plc_trans_frac <- plc_il6_s / max(plc_il6_s + plc_im, 1e-10)
  if (verbose) message(sprintf("  Placebo AUC: %.0f, Trans-frac: %.3f", plc_auc, plc_trans_frac))

  # ---- Drugs (parallel) ----
  has_future <- requireNamespace("future.apply", quietly = TRUE)
  drug_names <- setdiff(names(drug_list), "placebo")
  
  run_one_mod <- function(name) {
    info <- drug_list[[name]]
    message(sprintf("  Running %s...", info$label))
    tryCatch(run_qsp_simulation(
      drug = info$drug, dose_mg_kg = dose_mg_kg, regimen = regimen,
      n_doses = n_doses, t_end = t_end, parameters = base_params, verbose = FALSE), error = function(e) NULL)
  }
  
  if (has_future) {
    future::plan(future::multisession, workers = min(3, length(drug_names)))
    results <- future.apply::future_lapply(drug_names, run_one_mod, future.seed = TRUE)
    future::plan(future::sequential)
    names(results) <- drug_names
  } else {
    results <- list()
    for (name in drug_names) {
      results[[name]] <- run_one_mod(name)
    }
  }

  # ---- Summary ----
  summary_list <- list()
  for (name in names(results)) {
    res <- results[[name]]
    if (is.null(res) || is.null(res$results)) {
      summary_list[[name]] <- data.frame(modality = name, auc_crp_reduction = NA_real_,
        trans_signaling_fraction = NA_real_, stringsAsFactors = FALSE)
      next
    }
    df <- res$results; times <- df$time; crp <- df$CRP
    treated_auc <- trapz(times, crp)
    auc_red <- (plc_auc - treated_auc) / plc_auc * 100

    trough_occ <- qsp_trough_occupancy(res, regimen)
    max_occ <- max(compute_drug_occupancy(df$Drug_central, res$parameters$IC50_TCZ))

    il6_s <- mean(df$IL6_sIL6R, na.rm = TRUE)
    im <- mean(df$IL6_mIL6R, na.rm = TRUE)
    trans_frac <- il6_s / max(il6_s + im, 1e-10)

    summary_list[[name]] <- data.frame(
      modality = name, auc_crp_reduction = auc_red, max_occupancy = max_occ, trough_occupancy = trough_occ,
      trans_signaling_fraction = trans_frac, crp_auc_treated = treated_auc,
      crp_auc_baseline = plc_auc, placebo_trans_frac = plc_trans_frac,
      stringsAsFactors = FALSE)
  }
  summary_df <- do.call(rbind, summary_list)

  if (verbose) {
    message("  Modality summary:")
    for (i in seq_len(nrow(summary_df))) {
      message(sprintf("    %s: AUC CRP red = %.1f%%, trans-frac = %.2f",
        summary_df$modality[i], summary_df$auc_crp_reduction[i],
        summary_df$trans_signaling_fraction[i]))
    }
  }

  crp_plot <- .plot_crp_comparison(results, plc, names(drug_list)[names(drug_list) != "placebo"],
    dose_mg_kg, regimen, t_end)
  trans_plot <- .plot_trans_signaling(summary_df, plc_trans_frac)

  list(summary = summary_df, individual_results = c(results, list(placebo = plc)),
       crp_plot = crp_plot, trans_plot = trans_plot)
}

trapz <- function(x, y) {
  stopifnot(length(x) == length(y)); n <- length(x)
  if (n < 2) return(0)
  dx <- diff(x); y_avg <- (head(y, -1) + tail(y, -1)) / 2; sum(dx * y_avg)
}

.plot_crp_comparison <- function(results, plc, modalities, dose_mg_kg, regimen, t_end, plot_dir = "figures") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  plot_df <- data.frame(time = plc$results$time, crp = plc$results$CRP, modality = "Placebo", stringsAsFactors = FALSE)
  for (name in modalities) {
    res <- results[[name]]
    if (!is.null(res) && !is.null(res$results)) {
      plot_df <- rbind(plot_df, data.frame(time = res$results$time, crp = res$results$CRP,
        modality = name, stringsAsFactors = FALSE))
    }
  }
  colors <- c("Placebo" = "gray50", "tocilizumab" = "#E41A1C", "ziltivekimab" = "#377EB8", "sgp130Fc" = "#4DAF4A")
  avail_colors <- colors[intersect(names(colors), unique(plot_df$modality))]
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = time / 168, y = crp, color = modality)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_color_manual(values = avail_colors) +
    ggplot2::scale_x_continuous(breaks = seq(0, t_end / 168, by = 12)) +
    ggplot2::labs(x = "Time (weeks)", y = "CRP (nM)", title = "CRP Time Course by Modality",
      subtitle = sprintf("%d mg/kg %s", dose_mg_kg, regimen)) +
    ggplot2::theme_minimal(base_size = 12) + ggplot2::theme(legend.position = "bottom")
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  ggplot2::ggsave(file.path(plot_dir, "modality_crp_comparison.png"), p, width = 8, height = 5,
    dpi = qsp_config$output$plot_dpi %||% 300)
  p
}

.plot_trans_signaling <- function(summary_df, plc_trans_frac, plot_dir = "figures") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  df <- summary_df[!is.na(summary_df$trans_signaling_fraction), ]
  if (nrow(df) == 0) return(NULL)
  trans_vals <- c(Placebo = plc_trans_frac, setNames(df$trans_signaling_fraction, df$modality))
  trans_df <- data.frame(modality = names(trans_vals), trans_fraction = as.numeric(trans_vals),
    stringsAsFactors = FALSE)
  p <- ggplot2::ggplot(trans_df, ggplot2::aes(x = modality, y = trans_fraction, fill = modality)) +
    ggplot2::geom_bar(stat = "identity", width = 0.6) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Modality", y = "Soluble-complex fraction", title = "Soluble-complex fraction by modality",
      subtitle = "Mean IL-6:sIL6R divided by the sum of soluble and membrane IL-6 complexes") +
    ggplot2::theme_minimal(base_size = 12) + ggplot2::theme(legend.position = "none")
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  ggplot2::ggsave(file.path(plot_dir, "modality_trans_signaling.png"), p, width = 7, height = 5,
    dpi = qsp_config$output$plot_dpi %||% 300)
  p
}

`%||%` <- function(a, b) if (is.null(a)) b else a
