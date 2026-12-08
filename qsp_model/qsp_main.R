#' Main QSP Model Assembly
#'
#' Unified ODE function combining all modules (PK/PD, IL-6 signaling,
#' hepatic response, vascular plaque) and a high-level simulation wrapper.
#'
#' @details
#' The full QSP model consists of four coupled modules:
#'   1. **PK/PD**: 2-compartment mAb PK with TMDD
#'   2. **IL-6 Signaling**: Classical vs trans-signaling, JAK/STAT3, SOCS3
#'   3. **Hepatic Response**: CRP, fibrinogen production/clearance
#'   4. **Vascular Plaque**: Macrophage recruitment, foam cells, necrotic core
#'
#' The unified ODE function \code{qsp_ode} calls each module's ODE function
#' and concatenates the derivatives. Drug effects are computed from the
#' PK-driven drug concentration and applied to the signaling module.
#'
#' @param t Time (hours).
#' @param y Named vector of all state variables.
#' @param p Named list of all model parameters.
#' @param drug_effect List with \code{cis_inhibit} and \code{trans_inhibit} (0-1).
#'   Computed internally from drug concentration if NULL.
#' @return A list \code{list(dydt)} containing all derivatives in state order.
#' @export
#' @examples
#' source("qsp_model/qsp_main.R")
#' # Run a quick test with no drug
#' results <- run_qsp_simulation(
#'   drug = NULL,
#'   dose_mg_kg = 0,
#'   regimen = "Q4W",
#'   n_doses = 1,
#'   t_end = 168,
#'   parameters = qsp_config$parameters,
#'   initial_conditions = qsp_config$initial_conditions
#' )
#' print(names(results))
qsp_ode <- function(t, y, p, drug_effect = NULL) {

  .load_qsp_modules()

  # ---- Compute drug effect from PK state if not provided ----
  if (is.null(drug_effect)) {
    drug_conc <- y[["Drug_central"]] %||% 0
    IC50      <- p$IC50_TCZ %||% 0.5
    Emax      <- p$Emax_TCZ  %||% 0.95
    occ       <- drug_conc / (drug_conc + IC50 + 1e-12)
    effect    <- Emax * occ
    drug_effect <- list(
      cis_inhibit  = effect * (p$cis_inhibit_factor %||% 1.0),
      trans_inhibit = effect * (p$trans_inhibit_factor %||% 0.3)  # drug-specific trans-inhibit factor
    )
  }

  # ---- Partition state vector by module ----
  # PK states
  pk_names <- c("Drug_central", "Drug_periph", "Free_R", "Drug_R_complex")
  pk_states <- y[pk_names]
  if (any(is.na(pk_states))) stop("Missing PK states: ", paste(pk_names[is.na(pk_states)], collapse=", "))

  # IL-6 signaling states
  sig_names <- c("IL6_free", "IL6_mIL6R", "IL6_sIL6R", "CIS_complex",
                  "TS_complex", "pSTAT3", "SOCS3", "sIL6R")
  sig_states <- y[sig_names]
  if (any(is.na(sig_states))) stop("Missing signaling states: ", paste(sig_names[is.na(sig_states)], collapse=", "))

  # Hepatic states
  hep_names <- c("CRP", "Fibrinogen", "NFkB")
  hep_states <- y[hep_names]
  if (any(is.na(hep_states))) stop("Missing hepatic states: ", paste(hep_names[is.na(hep_names)], collapse=", "))

  # Lipid states
  lipid_names <- c("PCSK9", "LDL", "HDL")
  lipid_states <- y[lipid_names]
  if (any(is.na(lipid_states))) stop("Missing lipid states: ", paste(lipid_names[is.na(lipid_states)], collapse=", "))

  # Plaque states
  plaq_names <- c("Macrophages", "Foam_cells", "Necrotic_core", "Fibrous_cap")
  plaq_states <- y[plaq_names]
  if (any(is.na(plaq_states))) stop("Missing plaque states: ", paste(plaq_names[is.na(plaq_states)], collapse=", "))

  # ---- Call PK/PD module ----
  dosing <- p[["dosing_schedule"]] %||% NULL
  pk_dydt <- tryCatch(
    pkpd_module(t, pk_states, p, dosing),
    error = function(e) {
      warning("PK module error: ", conditionMessage(e))
      list(dydt = rep(0, length(pk_states)))
    }
  )

  # ---- Call IL-6 signaling module ----
  sig_states_full <- c(sig_states, Free_R = y[["Free_R"]] %||% 1.0)
  sig_dydt <- tryCatch(
    il6_signaling(t, sig_states_full, p, drug_effect),
    error = function(e) {
      warning("Signaling module error: ", conditionMessage(e))
      list(dydt = rep(0, length(sig_states_full)))
    }
  )

  # ---- Combine Free_R derivatives from PK (TMDD) and signaling (cis-binding + shedding) ----
  # PK module: dFree_R_PK = k_syn_R - k_deg_R * Free_R - k_on * Drug * Free_R + k_off * DR
  # Signaling module: dFree_R_sig = k_syn_R - k_deg_R * Free_R - k_on_cis * IL6 * Free_R + k_off_cis * IL6_mIL6R - k_shed * Free_R
  # Combined: use signaling as base, add TMDD binding terms from PK, subtract duplicated synthesis/degradation
  dFree_R_PK <- pk_dydt$dydt[["Free_R"]] %||% 0
  dFree_R_sig <- sig_dydt$dydt[["Free_R"]] %||% 0
  # Extract TMDD-only contribution from PK (binding terms only)
  dFree_R_combined <- dFree_R_sig + (dFree_R_PK - (p$k_syn_R - p$k_deg_R * (y[["Free_R"]] %||% 1.0)))

  # ---- Call hepatic response module ----
  # Pass pSTAT3 from signaling as input
  hep_states_full <- c(hep_states, pSTAT3 = y[["pSTAT3"]] %||% 0.05)
  hep_dydt <- tryCatch(
    hepatic_response(t, hep_states_full, p),
    error = function(e) {
      warning("Hepatic module error: ", conditionMessage(e))
      list(dydt = rep(0, length(hep_states_full)))
    }
  )

  # ---- Call hepatic lipid module ----
  # Pass pSTAT3 from signaling as input
  lipid_states_full <- c(lipid_states, pSTAT3 = y[["pSTAT3"]] %||% 0.05)
  lipid_dydt <- tryCatch(
    hepatic_lipid(t, lipid_states_full, p),
    error = function(e) {
      warning("Lipid module error: ", conditionMessage(e))
      list(dydt = rep(0, length(lipid_states_full)))
    }
  )

  # ---- Call vascular plaque module ----
  # Pass NFkB, IL6_free, and LDL from state vector
  plaq_states_full <- c(plaq_states,
                         NFkB = y[["NFkB"]] %||% 0.1,
                         IL6_free = y[["IL6_free"]] %||% 0.01)
  ldl_from_states <- y[["LDL"]] %||% (p[["LDL_base"]] %||% 100)
  plaq_dydt <- tryCatch(
    vascular_plaque(t, plaq_states_full, p, ldl_input = ldl_from_states),
    error = function(e) {
      warning("Plaque module error: ", conditionMessage(e))
      list(dydt = rep(0, length(plaq_states_full)))
    }
  )

  # ---- Call MACE endpoint module ----
  mace_state <- c(MACE_cumulative = y[["MACE_cumulative"]] %||% 0)
  mace_result <- tryCatch(
    mace_endpoint(t, c(mace_state, y), p),
    error = function(e) {
      warning("MACE endpoint error: ", conditionMessage(e))
      list(dydt = c(MACE_cumulative = 0))
    }
  )

  # ---- Concatenate all derivatives ----
  # Order MUST match qsp_config$initial_conditions exactly:
  # PK (4) -> Signaling (8) -> Hepatic (3) -> Lipid (3) -> MACE (1) -> Plaque (4)
  dydt <- c(
    # PK
    Drug_central   = pk_dydt$dydt[["Drug_central"]],
    Drug_periph    = pk_dydt$dydt[["Drug_periph"]],
    Free_R         = dFree_R_combined,      # Combined PK (TMDD) + signaling (cis-binding + shedding)
    Drug_R_complex = pk_dydt$dydt[["Drug_R_complex"]],

    # IL-6 signaling
    IL6_free       = sig_dydt$dydt[["IL6_free"]],
    IL6_mIL6R      = sig_dydt$dydt[["IL6_mIL6R"]],
    IL6_sIL6R      = sig_dydt$dydt[["IL6_sIL6R"]],
    CIS_complex    = sig_dydt$dydt[["CIS_complex"]],
    TS_complex     = sig_dydt$dydt[["TS_complex"]],
    pSTAT3         = sig_dydt$dydt[["pSTAT3"]],
    SOCS3          = sig_dydt$dydt[["SOCS3"]],
    sIL6R          = sig_dydt$dydt[["sIL6R"]],

    # Hepatic
    CRP            = hep_dydt$dydt[["CRP"]],
    Fibrinogen     = hep_dydt$dydt[["Fibrinogen"]],
    NFkB           = hep_dydt$dydt[["NFkB"]],

    # Lipid
    PCSK9          = lipid_dydt$dydt[["PCSK9"]],
    LDL            = lipid_dydt$dydt[["LDL"]],
    HDL            = lipid_dydt$dydt[["HDL"]],

    # MACE endpoint (must come before plaque to match initial_conditions order)
    MACE_cumulative = mace_result$dydt[["MACE_cumulative"]],

    # Plaque
    Macrophages    = plaq_dydt$dydt[["Macrophages"]],
    Foam_cells     = plaq_dydt$dydt[["Foam_cells"]],
    Necrotic_core  = plaq_dydt$dydt[["Necrotic_core"]],
    Fibrous_cap    = plaq_dydt$dydt[["Fibrous_cap"]]
  )

  list(dydt = dydt)
}

#' Run full QSP simulation
#'
#' High-level wrapper that sets up parameters, initial conditions,
#' dosing events, and runs the ODE solver.
#'
#' @param drug Character; drug name ("tocilizumab", "ziltivekimab", "sgp130Fc")
#'   or NULL for no drug.
#' @param dose_mg_kg Numeric; dose in mg/kg.
#' @param regimen Character; dosing frequency ("QW", "Q2W", "Q4W", "Q12W").
#' @param n_doses Integer; number of doses to administer.
#' @param t_end Numeric; simulation end time (hours).
#' @param parameters Named list; model parameters (overrides defaults).
#' @param initial_conditions Named list; initial conditions (overrides defaults).
#' @param verbose Logical; whether to print progress messages.
#' @return List containing:
#'   \itemize{
#'     \item \code{results}: data.frame of time-series outputs
#'     \item \code{parameters}: final parameter set used
#'     \item \code{dosing_times}: vector of actual dosing times
#'     \item \code{metrics}: derived metrics at final timepoint
#'   }
#' @export
#' @examples
#' \dontrun{
#' results <- run_qsp_simulation(
#'   drug = "tocilizumab",
#'   dose_mg_kg = 8,
#'   regimen = "Q4W",
#'   n_doses = 3,
#'   t_end = 2016,
#'   parameters = qsp_config$parameters,
#'   initial_conditions = qsp_config$initial_conditions
#' )
#' plot_qsp_results(results$results, variables = c("CRP", "pSTAT3", "Drug_central"))
#' }
run_qsp_simulation <- function(drug = NULL,
                                dose_mg_kg = 0,
                                regimen = "Q4W",
                                n_doses = 1,
                                t_end = 168,
                                parameters = NULL,
                                initial_conditions = NULL,
                                verbose = TRUE) {

  .load_qsp_modules()


  # ---- Resolve parameters ----
  if (is.null(parameters)) {
    parameters <- qsp_config$parameters
  } else {
    parameters <- modifyList(qsp_config$parameters, parameters)
  }

  # ---- Resolve initial conditions ----
  if (is.null(initial_conditions)) {
    initial_conditions <- qsp_config$initial_conditions
  } else {
    initial_conditions <- modifyList(qsp_config$initial_conditions, initial_conditions)
  }

  # ---- Compute dosing times ----
  dosing_times <- compute_dosing_times(regimen, n_doses, t_end)

  # ---- Convert dose to nM ----
  # Molecular weight assumptions (Da):
  mw_drugs <- list(
    tocilizumab  = 148000,  # IgG1 mAb
    ziltivekimab = 148000,  # IgG1 mAb (anti-IL-6)
    sgp130Fc     = 100000   # Fusion protein
  )

  if (!is.null(drug) && drug %in% names(mw_drugs)) {
    mw <- mw_drugs[[drug]]
    # mg/kg -> nM for 70 kg person, Vc in L
    weight_kg <- 70
    V_c <- parameters$V_c %||% 3.0
    dose_nM <- (dose_mg_kg * weight_kg * 1e6) / mw  # Total nM in body
    dose_conc <- dose_nM / V_c  # Concentration in central compartment
  } else {
    dose_nM     <- 0
    dose_conc   <- 0
  }

  # ---- Set up drug effect parameters ----
  if (!is.null(drug)) {
    # Map drug name to config key
    drug_key_map <- list(
      tocilizumab  = "TCZ",
      ziltivekimab = "ZIL",
      sgp130Fc     = "SGP"
    )
    key <- drug_key_map[[drug]] %||% "TCZ"

    IC50_key <- paste0("IC50_", key)
    Emax_key <- paste0("Emax_",  key)
    parameters[["IC50_TCZ"]] <- parameters[[IC50_key]] %||% parameters[["IC50_TCZ"]]
    parameters[["Emax_TCZ"]]  <- parameters[[Emax_key]]  %||% parameters[["Emax_TCZ"]]

    # Drug-specific inhibition profile
    if (drug == "ziltivekimab") {
      # Anti-IL-6: blocks both cis and trans equally
      parameters[["cis_inhibit_factor"]]  <- parameters[["ZIL_cis_inhibit_factor"]] %||% 1.0
      parameters[["trans_inhibit_factor"]] <- parameters[["ZIL_trans_inhibit_factor"]] %||% 1.0
    } else if (drug == "tocilizumab") {
      # Anti-IL6R: primarily cis, partial trans
      parameters[["cis_inhibit_factor"]]  <- parameters[["TCZ_cis_inhibit_factor"]] %||% 1.0
      parameters[["trans_inhibit_factor"]] <- parameters[["TCZ_trans_inhibit_factor"]] %||% 0.3
    } else if (drug == "sgp130Fc") {
      # sgp130Fc: trans-selective
      parameters[["cis_inhibit_factor"]]  <- parameters[["SGP_cis_inhibit_factor"]] %||% 0.0
      parameters[["trans_inhibit_factor"]] <- parameters[["SGP_trans_inhibit_factor"]] %||% 1.0
    }
  }

  # ---- Build dosing schedule ----
  if (length(dosing_times) > 0 && dose_conc > 0) {
    parameters[["dosing_schedule"]] <- list(
      times  = dosing_times,
      doses  = rep(dose_conc, length(dosing_times)),
      route  = if (!is.null(drug) && drug == "ziltivekimab") "sc" else "iv",
      bioavail = if (!is.null(drug) && drug == "ziltivekimab") 0.7 else 1.0
    )
  }

  # ---- Build initial state vector ----
  y0 <- unlist(initial_conditions)
  names(y0) <- names(initial_conditions)

  # ---- Set up dosing events for deSolve ----
  events <- NULL
  if (length(dosing_times) > 0 && dose_conc > 0) {
    route <- if (!is.null(drug) && drug == "ziltivekimab") "sc" else "iv"
    F     <- if (route == "sc") 0.7 else 1.0

    if (route == "iv") {
      event_data <- data.frame(
        var  = rep("Drug_central", length(dosing_times)),
        time = dosing_times,
        value = rep(dose_conc, length(dosing_times)),
        method = rep("add", length(dosing_times)),
        stringsAsFactors = FALSE
      )
      events <- list(data = event_data)
    } else {
      # SC: add to central scaled by bioavailability
      event_data <- data.frame(
        var  = rep("Drug_central", length(dosing_times)),
        time = dosing_times,
        value = rep(dose_conc * F, length(dosing_times)),
        method = rep("add", length(dosing_times)),
        stringsAsFactors = FALSE
      )
      events <- list(data = event_data)
    }
  }

  # ---- Time vector ----
  # Use sparse output for long simulations (>500h) to control memory
  t_end <- as.numeric(t_end)[1]  # ensure scalar
  use_sparse <- isTRUE(qsp_config$time$sparse_output) && t_end > 500
  if (use_sparse) {
    step <- qsp_config$time$sparse_step %||% 24
    times <- sort(unique(c(seq(0, t_end, by = step), dosing_times, t_end)))
  } else {
    times <- seq(0, t_end, length.out = max(1000, t_end * 6))
  }

  # ---- Run ODE solver ----
  if (verbose) {
    message(sprintf("Running QSP simulation: t = 0 to %g hours", t_end))
    if (!is.null(drug)) {
      message(sprintf("  Drug: %s, dose: %g mg/kg, %d doses (%s)",
                       drug, dose_mg_kg, n_doses, regimen))
    }
  }

  results <- tryCatch({
    deSolve::ode(
      y     = y0,
      times = times,
      func  = qsp_ode,
      parms = parameters,
      method = "lsoda",
      events = events,
      atol   = 1e-8,
      rtol   = 1e-8
    )
  }, error = function(e) {
    stop("ODE solver failed: ", conditionMessage(e))
  })

  # ---- Convert to data.frame ----
  results_df <- as.data.frame(results)
  if (tail(results_df$time, 1) != t_end || any(!is.finite(as.matrix(results_df)))) {
    stop("QSP solver returned an incomplete or non-finite trajectory.")
  }

  # ---- Compute metrics ----
  metrics <- compute_all_metrics(results_df, parameters)

  if (verbose) {
    message("Simulation complete.")
    message(sprintf("  Output: %d timepoints, %d states",
                     nrow(results_df), ncol(results_df) - 1))
  }

  list(
    results      = results_df,
    parameters   = parameters,
    dosing_times = dosing_times,
    metrics      = metrics
  )
}

#' Compute dosing times from regimen specification
#'
#' Converts a dosing frequency string and number of doses into
#' a vector of absolute dosing times.
#'
#' @param regimen Character; dosing frequency ("QW", "Q2W", "Q4W", "Q12W").
#' @param n_doses Integer; number of doses.
#' @param t_end Numeric; maximum simulation time (hours).
#' @return Numeric vector of dosing times (hours).
#' @export
#' @examples
#' times <- compute_dosing_times("Q4W", n_doses = 3, t_end = 2016)
#' print(times)
compute_dosing_times <- function(regimen, n_doses, t_end) {

  # Dosing interval in hours
  interval_hours <- switch(regimen,
    "QW"   = 168,   # Weekly
    "Q2W"  = 336,   # Every 2 weeks
    "Q4W"  = 672,   # Every 4 weeks
    "QM"   = 730,   # One twelfth of a 365-day year
    "Q12W" = 2016,  # Every 12 weeks
    "QD"   = 24,    # Daily
    672             # Default: Q4W
  )

  if (is.null(n_doses) || length(n_doses) == 0 || is.na(n_doses)) {
    n_doses <- max(1L, ceiling(t_end / interval_hours))
  }

  n_doses <- as.integer(n_doses)
  if (n_doses <= 0) return(numeric(0))

  times <- seq(0, by = interval_hours, length.out = n_doses)
  times[times <= t_end]
}

#' Compute drug occupancy using E_max model
#'
#' Fractional target occupancy as a function of drug concentration,
#' IC50, and maximum effect.
#'
#' @param drug_conc Free drug concentration (nM).
#' @param IC50 Half-maximal inhibitory concentration (nM).
#' @param Emax Maximum achievable effect (0-1).
#' @return Fractional occupancy scaled by Emax.
#' @export
#' @examples
#' occ <- compute_drug_occupancy(drug_conc = 10, IC50 = 0.5, Emax = 0.95)
#' print(occ)
compute_drug_occupancy <- function(drug_conc, IC50, Emax = 1.0) {
  Emax * drug_conc / (drug_conc + IC50 + 1e-12)
}

# Concentration-based occupancy immediately before the last completed dosing interval ends.
qsp_trough_occupancy <- function(sim, regimen) {
  intervals <- c(QD = 24, QW = 168, Q2W = 336, Q4W = 672, QM = 730, Q12W = 2016)
  interval <- unname(intervals[regimen])
  if (regimen == "single" || !is.finite(interval)) interval <- Inf
  doses <- sim$dosing_times
  horizon <- tail(sim$results$time, 1)
  last <- if (length(doses)) tail(doses, 1) else 0
  trough <- if (horizon < last + interval && length(doses) > 1L) last else min(last + interval, horizon)
  conc <- approx(sim$results$time, sim$results$Drug_central, xout = trough)$y
  compute_drug_occupancy(conc, sim$parameters$IC50_TCZ)
}

#' Compute all derived metrics from simulation results
#'
#' Computes signaling ratios, hepatic fold-changes, plaque vulnerability,
#' and PK summary metrics from the full simulation output.
#'
#' @param results Data.frame of simulation output (from deSolve::ode).
#' @param p Named list of model parameters.
#' @return List of named vectors for each metric category.
#' @export
#' @examples
#' source("qsp_model/qsp_main.R")
#' # Minimal example with pre-built results
#' times <- seq(0, 168, by = 24)
#' res <- data.frame(time = times,
#'                   CRP = 20, Fibrinogen = 800, NFkB = 0.1,
#'                   pSTAT3 = 0.05, SOCS3 = 0.5, CIS_complex = 0.001,
#'                   TS_complex = 0.005, sIL6R = 5, Free_R = 1,
#'                   IL6_free = 0.01, IL6_mIL6R = 0.001, IL6_sIL6R = 0.005,
#'                   Macrophages = 100, Foam_cells = 20,
#'                   Necrotic_core = 5, Fibrous_cap = 50,
#'                   Drug_central = 0, Drug_periph = 0, Drug_R_complex = 0)
#' metrics <- compute_all_metrics(res, qsp_config$parameters)
#' names(metrics)
compute_all_metrics <- function(results, p) {

  # Get final timepoint
  last_row <- results[nrow(results), ]

  # Signaling metrics
  sig_metrics <- tryCatch(
    compute_signaling_metrics(last_row, p),
    error = function(e) list()
  )

  # Hepatic metrics
  hep_metrics <- tryCatch(
    compute_hepatic_metrics(last_row, p),
    error = function(e) list()
  )

  # Plaque metrics
  plaq_metrics <- tryCatch(
    compute_plaque_metrics(last_row),
    error = function(e) list()
  )

  # Lipid metrics
  lipid_metrics <- tryCatch(
    compute_lipid_metrics(last_row, p),
    error = function(e) list()
  )

  # MACE metrics
  mace_metrics <- tryCatch(
    compute_mace_metrics(results, p),
    error = function(e) list()
  )

  # PK metrics
  pk_metrics <- list(
    C_max      = max(results[["Drug_central"]], na.rm = TRUE),
    C_trough   = min(results[["Drug_central"]][results[["time"]] >= max(results[["time"]]) - 24], na.rm = TRUE),
    AUC_last   = sum(diff(results[["time"]]) * (head(results[["Drug_central"]], -1) + tail(results[["Drug_central"]], -1)) / 2),
    R_occupancy = calculate_occupancy(
      drug_conc = last_row[["Drug_central"]] %||% 0,
      Kd = p$k_off / p$k_on %||% 0.1
    )
  )

  list(
    signaling = sig_metrics,
    hepatic   = hep_metrics,
    lipid     = lipid_metrics,
    plaque    = plaq_metrics,
    mace      = mace_metrics,
    pk        = pk_metrics
  )
}

#' Plot QSP simulation results
#'
#' Creates multi-panel ggplot2 visualizations of selected state variables
#' from a QSP simulation.
#'
#' @param results Data.frame of simulation output (must include \code{time} column).
#' @param variables Character vector; state variable names to plot.
#'   If NULL, plots all available states.
#' @param n_cols Integer; number of columns in the facet grid.
#' @param y_scales Character; "fixed" or "free" for facet y-axis scaling.
#' @return A ggplot2 object.
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_main.R")
#' res <- run_qsp_simulation(drug = NULL, t_end = 168)
#' p <- plot_qsp_results(res$results, variables = c("CRP", "pSTAT3", "Drug_central"))
#' print(p)
#' }
plot_qsp_results <- function(results, variables = NULL, n_cols = 3, y_scales = "free") {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting. Install with install.packages('ggplot2')")
  }

  if (is.null(variables)) {
    variables <- setdiff(names(results), "time")
  }

  # Filter to available columns
  available <- intersect(variables, names(results))
  if (length(available) == 0) {
    stop("None of the requested variables are in the results.")
  }

  # Reshape to long format
  df_long <- stats::reshape(
    results[, c("time", available)],
    direction  = "long",
    varying    = available,
    v.names    = "value",
    timevar    = "variable",
    times      = available,
    idvar      = "id"
  )
  rownames(df_long) <- NULL

  scales_choice <- if (y_scales == "free") "free_y" else "fixed"

  p <- ggplot2::ggplot(df_long, ggplot2::aes(x = time, y = value)) +
    ggplot2::geom_line(linewidth = 0.8, color = "#2563EB") +
    ggplot2::facet_wrap(~variable, scales = scales_choice, ncol = n_cols) +
    ggplot2::labs(
      x = "Time (hours)",
      y = "Value",
      title = "QSP Simulation Results"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "#F1F5F9"),
      panel.grid.minor = ggplot2::element_blank()
    )

  p
}

# ---- Internal helper: load config and module files (runs once) ----
# Automatically sources qsp_config.R and all module files if their
# main functions are not yet available in the global environment.
# Uses a sentinel in .GlobalEnv so it only runs once per R session,
# even when called from inside the ODE function.
.load_qsp_modules <- function() {

  required_functions <- c(
    "il6_signaling", "hepatic_response", "hepatic_lipid",
    "vascular_plaque", "mace_endpoint", "pkpd_module"
  )
  if (isTRUE(.qsp_modules_loaded) &&
      all(vapply(required_functions, exists, logical(1), envir = globalenv(), mode = "function"))) {
    return(invisible(FALSE))
  }

  # Determine the directory where this file lives
  this_file <- tryCatch(
    rstudioapi::getSourceEditorContext()$path,
    error = function(e) NULL
  )

  if (is.null(this_file) || !file.exists(this_file)) {
    # Fallback: search common locations
    candidates <- c(
      "qsp_model/qsp_main.R",
      file.path(getwd(), "qsp_model", "qsp_main.R"),
      file.path(getwd(), "qsp_model"),
      file.path(dirname(getwd()), "qsp_model", "qsp_main.R"),
      file.path(dirname(getwd()), "qsp_model")
    )
    for (cand in candidates) {
      if (dir.exists(cand)) {
        qsp_dir <- cand
        break
      } else if (file.exists(cand)) {
        qsp_dir <- dirname(cand)
        break
      }
    }
  } else {
    qsp_dir <- dirname(this_file)
  }

  # Safety: if qsp_dir was never set, use getwd-based path
  if (!exists('qsp_dir')) {
    qsp_dir <- file.path(getwd(), 'qsp_model')
  }

  if (!dir.exists(qsp_dir)) {
    # Last resort: assume qsp_model is in working directory
    qsp_dir <- file.path(getwd(), "qsp_model")
    if (!dir.exists(qsp_dir)) {
      .qsp_modules_loaded <<- TRUE
      return(invisible(NULL))
    }
  }

  # Source config if qsp_config not available
  if (!exists("qsp_config", envir = globalenv())) {
    cfg_file <- file.path(qsp_dir, "qsp_config.R")
    if (file.exists(cfg_file)) {
      source(cfg_file, local = FALSE)
    }
  }

  # Source module files if their main functions are not available
  module_files <- list(
    il6_signaling     = "il6_signaling.R",
    hepatic_response  = "hepatic_response.R",
    hepatic_lipid     = "hepatic_lipid.R",
    vascular_plaque   = "vascular_plaque.R",
    mace_endpoint     = "mace_endpoint.R",
    pkpd_module       = "pkpd_module.R"
  )

  for (func_name in names(module_files)) {
    if (!exists(func_name, envir = globalenv())) {
      mod_file <- file.path(qsp_dir, module_files[[func_name]])
      if (file.exists(mod_file)) {
        source(mod_file, local = FALSE)
      }
    }
  }

  # Mark as loaded so subsequent calls are no-ops
  .qsp_modules_loaded <<- TRUE
  invisible(TRUE)
}

# Initialize sentinel
if (!exists(".qsp_modules_loaded", envir = .GlobalEnv)) {
  .qsp_modules_loaded <- FALSE
}

# Helper: null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a

# Load modules when this file is sourced
.load_qsp_modules()
