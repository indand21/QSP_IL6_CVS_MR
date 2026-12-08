#' Instrument Selection for IL6R cis-pQTL MR Analysis
#'
#' Extracts and processes genetic instruments for IL6R from GWAS summary statistics.
#' Performs cis-window filtering, LD clumping, F-statistic calculation, and
#' colocalization setup. Generates diagnostic plots for instrument quality assessment.
#'
#' @section Pipeline Step:
#'   This is the first step in the MR analysis pipeline. It identifies independent
#'   genetic variants associated with IL6R protein levels within the cis-region.
#'
#' @section Functions:
#'   - \code{extract_il6r_instruments()}: Main instrument extraction function
#'   - \code{calculate_coloc_setup()}: Prepares colocalization parameters
#'   - \code{plot_instrument_selection()}: Creates diagnostic plots
#'
#' @details
#' The instrument selection process follows these steps:
#' \enumerate{
#'   \item Extract GWAS variants for IL6R protein levels
#'   \item Filter to cis-window around IL6R gene (default: +/- 1Mb)
#'   \item Perform LD clumping to identify independent variants
#'   \item Calculate F-statistics to assess instrument strength
#'   \item Generate summary statistics and diagnostic plots
#' }
#'
#' @importFrom data.table fread fwrite data.table setkey setorder
#' @importFrom dplyr filter select mutate arrange distinct pull
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline
#'   geom_text labs theme_minimal theme element_text element_blank
#'   scale_color_gradient coord_cartesian ggsave
#' @importFrom purrr map_dfr
#' @importFrom stringr str_detect
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Extract IL6R instruments
#' instruments <- extract_il6r_instruments()
#'
#' # Setup colocalization
#' coloc_params <- calculate_coloc_setup(instruments)
#'
#' # Generate diagnostic plots
#' plot_instrument_selection(instruments)
#' }

# ==============================================================================
# Load configuration
# ==============================================================================

if (!exists("mr_config")) {
  config_path <- file.path(dirname(rstudioapi::getSourceEditorContext()$path), "mr_config.R")
  if (!file.exists(config_path)) {
    config_path <- "mr_analysis/mr_config.R"
  }
  source(config_path)
}

# ==============================================================================
# Instrument Extraction
# ==============================================================================

#' Extract IL6R cis-pQTL Instruments
#'
#' Extracts genetic variants associated with IL6R protein levels from GWAS
#' summary statistics, filters to the cis-region, performs LD clumping,
#' and calculates F-statistics for instrument strength assessment.
#'
#' @param gwas_data Optional data.table of GWAS summary statistics. If NULL,
#'   uses placeholder data for testing.
#' @param pval_threshold P-value threshold for instrument selection (default: 5e-8).
#' @param cis_window_kb Size of cis-window in kilobases (default: 1000).
#' @param ld_r2_threshold LD r-squared threshold for clumping (default: 0.01).
#' @param ld_population LD reference population (default: "EUR").
#' @param f_stat_threshold F-statistic threshold for weak instruments (default: 10).
#' @param save_instruments Whether to save instrument table to disk (default: TRUE).
#'
#' @return A data.table containing the selected instruments with columns:
#'   \describe{
#'     \item{SNP}{rsID of the variant}
#'     \item{chromosome}{Chromosome number}
#'     \item{position}{Base pair position}
#'     \item{beta}{Effect size (beta coefficient)}
#'     \item{se}{Standard error of beta}
#'     \item{pval}{P-value}
#'     \item{eaf}{Effect allele frequency}
#'     \item{effect_allele}{Effect allele}
#'     \item{other_allele}{Other allele}
#'     \item{F_stat}{F-statistic for instrument strength}
#'     \item{N}{Sample size}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' instruments <- extract_il6r_instruments()
#' print(nrow(instruments))
#' }
extract_il6r_instruments <- function(
  gwas_data = NULL,
  pval_threshold = mr_config$instrument$pval_threshold,
  cis_window_kb = mr_config$instrument$cis_window_kb,
  ld_r2_threshold = mr_config$instrument$ld_r2_threshold,
  ld_population = mr_config$instrument$ld_population,
  f_stat_threshold = mr_config$instrument$f_stat_threshold,
  save_instruments = TRUE
) {

  tryCatch({
    message("Starting IL6R instrument extraction...")

    # ---- Load or generate GWAS data ----
    if (is.null(gwas_data)) {
      # Query the IEU OpenGWAS API for exposure SNPs
      exposure_id <- mr_config$exposure_ids$sIL6R_protein
      message(sprintf("Querying IEU OpenGWAS API for exposure %s...", exposure_id))

      gwas_data <- tryCatch({
        TwoSampleMR::extract_instruments(
          outcomes = exposure_id,
          p1 = pval_threshold  # Use config threshold for pQTL
        )
      }, error = function(e) {
        message(sprintf("API query failed: %s. Using placeholder data.", e$message))
        NULL
      })

      if (is.null(gwas_data) || nrow(gwas_data) == 0) {
        message("No data from API. Using placeholder data for testing.")
        gwas_data <- .generate_placeholder_gwas()
      } else {
        # Convert API response to our expected column names
        # API returns columns with .exposure suffix:
        # id.exposure, chr.exposure, pos.exposure, SNP, effect_allele.exposure,
        # other_allele.exposure, eaf.exposure, beta.exposure, se.exposure,
        # pval.exposure, samplesize.exposure, exposure, mr_keep.exposure, ...
        gwas_data <- data.table::as.data.table(gwas_data)

        # Strip .exposure suffix from key columns
        col_map <- c(
          "chr.exposure" = "chromosome",
          "pos.exposure" = "position",
          "effect_allele.exposure" = "effect_allele",
          "other_allele.exposure" = "other_allele",
          "eaf.exposure" = "eaf",
          "beta.exposure" = "beta",
          "se.exposure" = "se",
          "pval.exposure" = "pval",
          "samplesize.exposure" = "N"
        )

        for (old_col in names(col_map)) {
          if (old_col %in% names(gwas_data)) {
            setnames(gwas_data, old_col, col_map[old_col])
          }
        }

        # Ensure character alleles
        gwas_data[, effect_allele := toupper(effect_allele)]
        gwas_data[, other_allele := toupper(other_allele)]

        # Add N column if missing
        if (!"N" %in% names(gwas_data))
          gwas_data[, N := NA_integer_]
      }
    }

    # Ensure data.table format
    if (!data.table::is.data.table(gwas_data)) {
      gwas_data <- data.table::as.data.table(gwas_data)
    }

    message(sprintf("  Loaded %d variants from GWAS", nrow(gwas_data)))

    # ---- Filter by p-value threshold ----
    sig_variants <- gwas_data[pval < pval_threshold]
    message(sprintf("  %d variants pass p < %.2e", nrow(sig_variants), pval_threshold))

    # ---- Filter to cis-window around IL6R ----
    il6r_pos <- mr_config$instrument$il6r_gene_region
    cis_window_bp <- cis_window_kb * 1000
    cis_lower <- il6r_pos[1] - cis_window_bp
    cis_upper <- il6r_pos[2] + cis_window_bp

    cis_variants <- sig_variants[
      position >= cis_lower & position <= cis_upper
    ]
    message(sprintf("  %d variants in cis-window (%.1f - %.1f Mb)",
                    nrow(cis_variants), cis_lower / 1e6, cis_upper / 1e6))

    # ---- LD Clumping ----
    # TODO: Implement actual LD clumping using one of:
    # 1. TwoSampleMR::clump_data() with IEU LD reference
    # 2. PLINK --clump with local reference panel
    # 3. Pre-computed LD matrix from 1000 Genomes EUR
    clumped_variants <- .perform_ld_clumping(
      cis_variants,
      r2_threshold = ld_r2_threshold,
      population = ld_population
    )
    message(sprintf("  %d independent variants after LD clumping", nrow(clumped_variants)))

    # ---- Calculate F-statistics ----
    clumped_variants <- .calculate_f_statistics(clumped_variants)

    # ---- Filter by F-statistic threshold ----
    strong_instruments <- clumped_variants[F_stat >= f_stat_threshold]
    weak_count <- sum(clumped_variants$F_stat < f_stat_threshold)
    if (weak_count > 0) {
      message(sprintf("  WARNING: %d variant(s) below F-stat threshold of %d",
                      weak_count, f_stat_threshold))
    }

    strong_instruments <- strong_instruments[order(-F_stat)]
    message(sprintf("  %d strong instruments retained (F >= %d)",
                    nrow(strong_instruments), f_stat_threshold))

    # ---- Save instruments ----
    if (save_instruments && nrow(strong_instruments) > 0) {
      instrument_path <- file.path(mr_config$paths$instruments, "il6r_instruments.csv")
      dir.create(dirname(instrument_path), showWarnings = FALSE, recursive = TRUE)
      data.table::fwrite(strong_instruments, instrument_path, row.names = FALSE)
      message(sprintf("  Instruments saved to %s", instrument_path))
    }

    # ---- Summary ----
    message("Instrument extraction complete.")
    message(sprintf("  Final instrument count: %d", nrow(strong_instruments)))
    if (nrow(strong_instruments) > 0) {
      message(sprintf("  Mean F-statistic: %.1f", mean(strong_instruments$F_stat)))
      message(sprintf("  F-statistic range: %.1f - %.1f",
                      min(strong_instruments$F_stat),
                      max(strong_instruments$F_stat)))
    }

    return(strong_instruments)

  }, error = function(e) {
    message(sprintf("ERROR in instrument extraction: %s", e$message))
    return(data.table::data.table())
  })
}

# ==============================================================================
# Colocalization Setup
# ==============================================================================

#' Calculate Colocalization Setup
#'
#' Prepares parameters and data structures for colocalization analysis
#' between the IL6R pQTL and outcome GWAS signals. Uses the coloc package
#' framework to assess whether the same causal variant drives both signals.
#'
#' @param instruments Data.table of selected instruments from extract_il6r_instruments().
#' @param outcome_gwas Optional data.table of outcome GWAS summary statistics.
#'   If NULL, returns configuration parameters only.
#' @param colocalization_method Method for colocalization (default: "coloc.abf").
#' @param prior_p1 Prior probability that any given SNP is associated with
#'   the exposure (default: 1e-4).
#' @param prior_p2 Prior probability that any given SNP is associated with
#'   the outcome (default: 1e-4).
#' @param prior_p12 Prior probability that any given SNP is associated with
#'   both exposure and outcome (default: 1e-5).
#'
#' @return A list containing:
#'   \describe{
#'     \item{dat1}{Exposure data formatted for coloc}
#'     \item{dat2}{Outcome data formatted for coloc (if outcome_gwas provided)}
#'     \item{parameters}{Colocalization parameters}
#'     \item{region}{Genomic region definition}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' instruments <- extract_il6r_instruments()
#' coloc_setup <- calculate_coloc_setup(instruments)
#' }
calculate_coloc_setup <- function(
  instruments,
  outcome_gwas = NULL,
  colocalization_method = "coloc.abf",
  prior_p1 = 1e-4,
  prior_p2 = 1e-4,
  prior_p12 = 1e-5
) {

  tryCatch({
    message("Setting up colocalization parameters...")

    if (nrow(instruments) == 0) {
      message("WARNING: No instruments provided for colocalization setup")
      return(NULL)
    }

    # ---- Prepare exposure data (dat1) ----
    # Ensure required columns exist
    required_cols <- c("SNP", "beta", "se", "pval", "position")
    missing_cols <- setdiff(required_cols, names(instruments))
    if (length(missing_cols) > 0) {
      stop(sprintf("Missing required columns: %s", paste(missing_cols, collapse = ", ")))
    }

    dat1 <- as.data.frame(instruments[, .(SNP, beta, se, pval)])
    dat1$type <- "quant"  # IL6R protein levels are quantitative

    # ---- Prepare outcome data (dat2) if provided ----
    dat2 <- NULL
    if (!is.null(outcome_gwas)) {
      if (!data.table::is.data.table(outcome_gwas)) {
        outcome_gwas <- data.table::as.data.table(outcome_gwas)
      }

      # Merge instruments with outcome GWAS to get overlapping SNPs
      overlapping <- merge(
        instruments[, .(SNP, position)],
        outcome_gwas,
        by = "SNP",
        all.x = FALSE
      )

      if (nrow(overlapping) == 0) {
        message("WARNING: No overlapping SNPs between exposure and outcome")
      } else {
        dat2 <- as.data.frame(overlapping[, .(SNP, beta, se, pval)])
        # TODO: Determine outcome type dynamically
        # Binary outcomes: type = "cc" with sN and s1 parameters
        # Quantitative outcomes: type = "quant"
        dat2$type <- "cc"  # Default to case-control for disease outcomes
        dat2$sN <- nrow(overlapping)  # TODO: Replace with actual sample size
      }
    }

    # ---- Colocalization parameters ----
    parameters <- list(
      p1 = prior_p1,
      p2 = prior_p2,
      p12 = prior_p12,
      method = colocalization_method
    )

    # ---- Region definition ----
    region <- list(
      chromosome = unique(instruments$chromosome)[1],  # TODO: Handle multi-chromosome
      start = min(instruments$position, na.rm = TRUE),
      end = max(instruments$position, na.rm = TRUE),
      gene = "IL6R"
    )

    coloc_setup <- list(
      dat1 = dat1,
      dat2 = dat2,
      parameters = parameters,
      region = region,
      n_snps_exposure = nrow(instruments),
      n_snps_outcome = ifelse(!is.null(dat2), nrow(dat2), 0)
    )

    message(sprintf("  Colocalization setup complete"))
    message(sprintf("  Exposure SNPs: %d", coloc_setup$n_snps_exposure))
    message(sprintf("  Outcome SNPs: %d", coloc_setup$n_snps_outcome))

    return(coloc_setup)

  }, error = function(e) {
    message(sprintf("ERROR in colocalization setup: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Colocalization Analysis
# ==============================================================================

#' Run Colocalization Analysis (coloc.abf)
#'
#' Performs Bayesian colocalization analysis between the IL6R cis-pQTL signal
#' and an outcome GWAS signal using the coloc package. Computes posterior
#' probabilities for five hypotheses (H0-H4) and returns a coloc-style
#' results object.
#'
#' @param coloc_setup List from \code{calculate_coloc_setup()} containing
#'   dat1 (exposure), dat2 (outcome), parameters, and region.
#' @param outcome_name Character; name of the outcome for labeling.
#' @param save_results Logical; whether to save results to disk.
#'
#' @return A list containing:
#'   \describe{
#'     \item{summary}{Data.frame with posterior probabilities (PP.H0-PP.H4)}
#'     \item{results}{Raw coloc.abf results object}
#'     \item{region}{Genomic region analyzed}
#'     \item{outcome_name}{Outcome name}
#'     \item{pass}{Logical; TRUE if PP.H4 > 0.75 (suggested colocalization threshold)}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' instruments <- extract_il6r_instruments()
#' coloc_setup <- calculate_coloc_setup(instruments)
#' coloc_res <- run_coloc_analysis(coloc_setup, outcome_name = "CAD")
#' print(coloc_res$summary)
#' }
run_coloc_analysis <- function(coloc_setup,
                                outcome_name = "outcome",
                                save_results = TRUE) {

  tryCatch({
    if (is.null(coloc_setup) || is.null(coloc_setup$dat1)) {
      message("WARNING: No coloc setup provided")
      return(NULL)
    }

    if (!requireNamespace("coloc", quietly = TRUE)) {
      message("ERROR: coloc package not installed. Install with install.packages('coloc')")
      return(NULL)
    }

    message(sprintf("Running colocalization analysis for %s...", outcome_name))

    dat1 <- coloc_setup$dat1
    dat2 <- coloc_setup$dat2

    if (is.null(dat2) || nrow(dat2) == 0) {
      message("WARNING: No outcome data available for colocalization")
      return(NULL)
    }

    # Ensure dat1 and dat2 have required coloc columns
    # coloc::coloc.abf expects datasets with: snp, beta, varbeta (or pvalues, N, s, type)
    # or MAF-based format: snp, pvalues, N, s, type, MAF

    # Build dataset 1 (exposure) in coloc format
    d1 <- list(
      snp     = dat1$SNP,
      beta    = dat1$beta,
      varbeta = dat1$se^2,
      type    = "quant",
      N       = max(dat1$N, na.rm = TRUE),
      sdY     = 1.0  # Standardized trait assumption
    )

    # Build dataset 2 (outcome) in coloc format
    # Determine if outcome is binary or quantitative
    outcome_type <- ifelse("sN" %in% names(dat2), "cc", "quant")
    s_param <- ifelse(outcome_type == "cc", 0.5, 1.0)

    d2 <- list(
      snp     = dat2$SNP,
      beta    = dat2$beta,
      varbeta = dat2$se^2,
      type    = outcome_type,
      N       = max(dat2$sN, dat2$N, na.rm = TRUE),
      sdY     = s_param
    )

    # Use coloc priors from setup, or defaults
    p1 <- coloc_setup$parameters$p1 %||% 1e-4
    p2 <- coloc_setup$parameters$p2 %||% 1e-4
    p12 <- coloc_setup$parameters$p12 %||% 1e-5

    # Run coloc.abf
    coloc_result <- coloc::coloc.abf(
      dataset1 = d1,
      dataset2 = d2,
      p1 = p1,
      p2 = p2,
      p12 = p12
    )

    # Extract summary
    summary_df <- data.frame(
      outcome = outcome_name,
      nsnps = coloc_result$summary["nsnps"],
      PP.H0 = coloc_result$summary["PP.H0.abf"],
      PP.H1 = coloc_result$summary["PP.H1.abf"],
      PP.H2 = coloc_result$summary["PP.H2.abf"],
      PP.H3 = coloc_result$summary["PP.H3.abf"],
      PP.H4 = coloc_result$summary["PP.H4.abf"],
      stringsAsFactors = FALSE
    )

    pass <- summary_df$PP.H4 > 0.75

    message(sprintf("  Colocalization complete: PP.H4 = %.3f (%s)",
                     summary_df$PP.H4,
                     ifelse(pass, "PASS", "FAIL")))

    # Save results
    if (save_results) {
      output_dir <- mr_config$paths$output
      if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

      out_file <- file.path(output_dir,
                            sprintf("coloc_%s.rds", outcome_name))
      saveRDS(coloc_result, out_file)
      message(sprintf("  Coloc results saved to %s", out_file))
    }

    list(
      summary = summary_df,
      results = coloc_result,
      region = coloc_setup$region,
      outcome_name = outcome_name,
      pass = pass
    )

  }, error = function(e) {
    message(sprintf("ERROR in colocalization analysis: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Plotting Functions
# ==============================================================================

#' Plot Instrument Selection Diagnostics
#'
#' Creates diagnostic plots for instrument selection including F-statistic
#' distribution and beta vs p-value scatter plot.
#'
#' @param instruments Data.table of selected instruments.
#' @param gwas_data Optional full GWAS data for context (shows all variants).
#' @param save_plot Whether to save plots to disk (default: TRUE).
#' @param plot_dir Directory to save plots (default: mr_config$figures).
#'
#' @return A list of ggplot objects (f_stat_plot, beta_plot).
#'
#' @export
#'
#' @examples
#' \dontrun{
#' instruments <- extract_il6r_instruments()
#' plots <- plot_instrument_selection(instruments)
#' }
plot_instrument_selection <- function(
  instruments,
  gwas_data = NULL,
  save_plot = mr_config$output$save_plots,
  plot_dir = mr_config$paths$figures
) {

  tryCatch({
    if (nrow(instruments) == 0) {
      message("WARNING: No instruments to plot")
      return(NULL)
    }

    plots <- list()

    # ---- F-statistic plot ----
    instruments$SNP <- factor(instruments$SNP,
                              levels = instruments$SNP[order(instruments$F_stat)])

    f_stat_plot <- ggplot2::ggplot(instruments, ggplot2::aes(x = SNP, y = F_stat)) +
      ggplot2::geom_col(ggplot2::aes(fill = F_stat), show.legend = FALSE) +
      ggplot2::geom_hline(
        yintercept = mr_config$instrument$f_stat_threshold,
        linetype = "dashed",
        color = "red",
        linewidth = 0.8
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = round(F_stat, 1)),
        vjust = -0.5,
        size = 3
      ) +
      ggplot2::labs(
        title = "IL6R Instrument F-Statistics",
        subtitle = sprintf("%d instruments (threshold F >= %d)",
                           nrow(instruments), mr_config$instrument$f_stat_threshold),
        x = "SNP",
        y = "F-statistic"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
        axis.title.x = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank()
      ) +
      ggplot2::scale_fill_gradient(low = "orange", high = "red")

    plots$f_stat_plot <- f_stat_plot

    # ---- Beta vs P-value plot (Manhattan-style) ----
    plot_data <- instruments[, .(SNP, beta, pval, F_stat)]
    plot_data$log_pval <- -log10(plot_data$pval)

    beta_plot <- ggplot2::ggplot(plot_data, ggplot2::aes(x = beta, y = log_pval)) +
      ggplot2::geom_point(
        ggplot2::aes(size = F_stat, color = F_stat),
        alpha = 0.8
      ) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::scale_color_gradient(low = "yellow", high = "red") +
      ggplot2::labs(
        title = "IL6R Instrument Effect Sizes",
        subtitle = "Beta coefficient vs -log10(p-value)",
        x = expression(beta ~ "(effect size)"),
        y = expression(-log[10] ~ "(p-value)"),
        size = "F-statistic",
        color = "F-statistic"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank()
      )

    plots$beta_plot <- beta_plot

    # ---- Save plots ----
    if (save_plot && !is.null(plot_dir)) {
      if (!dir.exists(plot_dir)) {
        dir.create(plot_dir, recursive = TRUE)
      }

      plot_format <- mr_config$output$plot_format
      plot_dpi <- mr_config$output$plot_dpi
      plot_width <- mr_config$output$plot_width
      plot_height <- mr_config$output$plot_height

      ggplot2::ggsave(
        filename = file.path(plot_dir, sprintf("instrument_f_statistics.%s", plot_format)),
        plot = f_stat_plot,
        width = plot_width,
        height = plot_height,
        dpi = plot_dpi
      )

      ggplot2::ggsave(
        filename = file.path(plot_dir, sprintf("instrument_beta_pval.%s", plot_format)),
        plot = beta_plot,
        width = plot_width,
        height = plot_height,
        dpi = plot_dpi
      )

      message(sprintf("  Plots saved to %s", plot_dir))
    }

    # ---- Print plots if in interactive session ----
    if (interactive()) {
      print(f_stat_plot)
      print(beta_plot)
    }

    return(plots)

  }, error = function(e) {
    message(sprintf("ERROR in plotting: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Internal Helper Functions
# ==============================================================================

#' Generate Placeholder GWAS Data
#'
#' Creates synthetic GWAS summary statistics for testing purposes.
#'
#' @param n_snps Number of SNPs to generate (default: 1000).
#' @return A data.table with GWAS summary statistics.
#' @keywords internal
.generate_placeholder_gwas <- function(n_snps = 1000) {

  message("Generating placeholder GWAS data for testing...")

  # IL6R gene region (chr1:152676000-152820000, GRCh37)
  il6r_center <- mean(mr_config$instrument$il6r_gene_region)
  window_size <- 2e6  # 2Mb window for testing

  set.seed(20260509)

  alleles <- c("A", "C", "G", "T")
  eff_allele <- sample(alleles, n_snps, replace = TRUE)
  oth_allele <- sample(alleles, n_snps, replace = TRUE)
  # Ensure they differ
  mismatches <- which(oth_allele == eff_allele)
  if (length(mismatches) > 0) {
    oth_allele[mismatches] <- "C"  # just pick a fixed alternative
  }

  pos_min <- il6r_center - window_size / 2
  pos_max <- il6r_center + window_size / 2
  positions <- sort(sample(seq(pos_min, pos_max, length.out = n_snps * 10), n_snps))

  gwas_data <- data.table::data.table(
    SNP = paste0("rs", 1000000 + seq_len(n_snps)),
    chromosome = 1L,
    position = positions,
    beta = rnorm(n_snps, mean = 0, sd = 0.1),
    se = runif(n_snps, min = 0.02, max = 0.15),
    pval = NA_real_,
    eaf = runif(n_snps, min = 0.05, max = 0.95),
    effect_allele = eff_allele,
    other_allele = oth_allele,
    N = sample(20000:50000, n_snps, replace = TRUE)
  )

  # Calculate p-values from beta/se (z-test approximation)
  gwas_data[, z := beta / se]
  gwas_data[, pval := 2 * pnorm(-abs(z))]

  # Inject some significant variants for testing
  n_sig <- 15
  sig_indices <- sample(seq_len(n_snps), n_sig)
  gwas_data[sig_indices, beta := runif(n_sig, 0.3, 0.8) * sample(c(-1, 1), n_sig, replace = TRUE)]
  gwas_data[sig_indices, se := runif(n_sig, 0.05, 0.1)]
  gwas_data[sig_indices, pval := 2 * pnorm(-abs(beta / se))]

  return(gwas_data)
}

#' Perform LD Clumping
#'
#' Performs LD-based clumping to identify independent genetic variants.
#'
#' @param variants Data.table of variants to clump.
#' @param r2_threshold LD r-squared threshold (default: 0.01).
#' @param population LD reference population (default: "EUR").
#' @return A data.table of clumped (independent) variants.
#' @keywords internal
.perform_ld_clumping <- function(
  variants,
  r2_threshold = 0.01,
  population = "EUR"
) {

  message(sprintf("  Performing LD clumping (r2 < %.2f, population: %s)...",
                  r2_threshold, population))

  # Primary approach: Use ieugwasr::ld_clump() with IEU OpenGWAS LD reference
  # Requires OPENGWAS_JWT environment variable to be set
  clumped_dt <- tryCatch({
    # Prepare data in ieugwasr format
    clump_dat <- data.frame(
      rsid = variants$SNP,
      pval = variants$pval,
      id = variants$exposure_id %||% "exposure",
      stringsAsFactors = FALSE
    )

    # Remove any NA p-values
    clump_dat <- clump_dat[!is.na(clump_dat$pval), ]

    if (nrow(clump_dat) == 0) {
      stop("No valid variants for LD clumping after filtering")
    }

    message(sprintf("  Calling ieugwasr::ld_clump() for %d variants...", nrow(clump_dat)))

    clumped <- ieugwasr::ld_clump(
      dat = clump_dat,
      clump_kb = mr_config$instrument$cis_window_kb,
      clump_r2 = r2_threshold,
      pop = population,
      bfile = NULL,      # Use IEU API LD reference
      plink_bin = NULL   # Use IEU API LD reference
    )

    message(sprintf("  ieugwasr LD clumping returned %d variants", nrow(clumped)))

    # Merge back with original variant data to retain all columns
    merged <- merge(
      variants,
      clumped[, c("rsid", "pval")],
      by.x = c("SNP", "pval"),
      by.y = c("rsid", "pval"),
      all.y = TRUE
    )

    data.table::as.data.table(merged)

  }, error = function(e) {
    message(sprintf("  WARNING: ieugwasr LD clumping failed: %s", e$message))
    message("  Falling back to distance-based greedy clumping (less accurate).")

    # Fallback: distance-based greedy clumping
    variants_ordered <- variants[order(pval)]  # Most significant first
    clumped_snps <- list()

    for (i in seq_len(nrow(variants_ordered))) {
      current_snp <- variants_ordered[i]

      in_ld <- FALSE
      for (selected in clumped_snps) {
        distance <- abs(current_snp$position - selected$position)
        if (distance < 500000) {  # 500kb fallback threshold
          in_ld <- TRUE
          break
        }
      }

      if (!in_ld) {
        clumped_snps[[length(clumped_snps) + 1]] <- current_snp
      }
    }

    if (length(clumped_snps) == 0) {
      return(data.table::data.table())
    }

    data.table::rbindlist(clumped_snps)
  })

  return(clumped_dt)
}

#' Calculate F-Statistics
#'
#' Calculates F-statistics for each instrument to assess strength.
#' F = (beta / se)^2 for single-variant instruments.
#'
#' @param instruments Data.table of instruments with beta and se columns.
#' @return The same data.table with an added F_stat column.
#' @keywords internal
.calculate_f_statistics <- function(instruments) {

  message("  Calculating F-statistics...")

  instruments[, F_stat := (beta / se)^2]

  # Flag weak instruments
  instruments[, is_weak := F_stat < mr_config$instrument$f_stat_threshold]

  n_weak <- sum(instruments$is_weak, na.rm = TRUE)
  if (n_weak > 0) {
    message(sprintf("  WARNING: %d weak instrument(s) detected (F < %d)",
                    n_weak, mr_config$instrument$f_stat_threshold))
  }

  return(instruments)
}
