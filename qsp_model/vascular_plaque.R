#' Vascular Plaque Inflammation ODE Module
#'
#' ODEs for macrophage recruitment, foam cell formation, necrotic core
#' accumulation, and fibrous cap dynamics in atherosclerotic plaque.
#'
#' @details
#' The module models:
#'   * Macrophage recruitment driven by MCP-1, IL-6, and NF-kB
#'   * Foam cell formation from macrophages + oxLDL
#'   * Necrotic core accumulation from foam cell apoptosis
#'   * Fibrous cap formation by smooth muscle cells and degradation by MMPs
#'
#' All constants are now read from qsp_config$parameters for sensitivity
#' analysis and virtual population support.
#'
#' @param t Time (hours).
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @param ldl_input Numeric; LDL concentration (mg/dL) from the lipid module.
#' @return A list \code{list(dydt)} containing the derivatives in state order.
#' @export
vascular_plaque <- function(t, y, p, ldl_input = NULL) {

  # Extract external inputs before with() block
  NFkB_in   <- if (!is.null(names(y)) && "NFkB" %in% names(y))   y[["NFkB"]]   else 0.1
  IL6_in    <- if (!is.null(names(y)) && "IL6_free" %in% names(y)) y[["IL6_free"]] else 0.01
  MCP1_in   <- if (!is.null(names(y)) && "MCP1" %in% names(y))   y[["MCP1"]]   else 0.5

  with(as.list(c(y, lapply(p, unname))), {

    # ---- Recruitment sensitivity parameters (from config) ----
    K_MCP1_recruit <- p$K_MCP1_recruit %||% 0.5
    K_IL6_recruit  <- p$K_IL6_recruit  %||% 0.3
    K_NFkB_recruit <- p$K_NFkB_recruit %||% 0.2

    # ---- Apoptosis and clearance rates (from config) ----
    k_Mac_apoptosis  <- p$k_Mac_apoptosis  %||% 0.002
    k_Foam_apoptosis <- p$k_Foam_apoptosis %||% 0.005
    k_efferocytosis  <- p$k_efferocytosis  %||% 0.028

    # ---- Lipid parameters (from config) ----
    oxLDL_baseline <- p$oxLDL_baseline %||% 1.0
    K_oxLDL_foam   <- p$K_oxLDL_foam   %||% 0.5
    ldl_base <- p$LDL_base %||% 100  # FIX: use p$ not global qsp_config
    oxLDL <- ldl_input * (oxLDL_baseline / ldl_base)

    # ---- Fibrous cap parameters (from config) ----
    k_cap_degrade  <- p$k_cap_degrade  %||% 0.005
    K_SMC_cap      <- p$K_SMC_cap      %||% 50.0

    # ---- Macrophage carrying capacity (from config) ----
    Mac_max        <- p$Mac_max %||% 500.0

    # Smooth muscle cells (simplified: proportional to fibrous cap)
    SMC <- Fibrous_cap / 2.0

    # ---- Macrophage recruitment ----
    recruit_signal <- (MCP1_in / (K_MCP1_recruit + MCP1_in)) +
                      (IL6_in  / (K_IL6_recruit  + IL6_in))  +
                      (NFkB_in / (K_NFkB_recruit + NFkB_in))

    capacity_term <- 1.0 - Macrophages / Mac_max

    dMacrophages <- k_Mac_recruit * recruit_signal * capacity_term +
                    k_efferocytosis * Necrotic_core * 0.1 -
                    k_Mac_apoptosis * Macrophages -
                    k_Foam_form * Macrophages * (oxLDL / (K_oxLDL_foam + oxLDL))

    # ---- Foam cell formation ----
    foam_formation <- k_Foam_form * Macrophages *
                     (oxLDL / (K_oxLDL_foam + oxLDL))

    dFoam_cells <- foam_formation -
                   k_Foam_clear   * Foam_cells -
                   k_Foam_apoptosis * Foam_cells

    # ---- Necrotic core (FIX: use config k_Necro_form) ----
    dNecrotic_core <- k_Foam_apoptosis * Foam_cells +
                      k_Necro_form * Foam_cells -
                      k_efferocytosis * Necrotic_core

    # ---- Fibrous cap dynamics ----
    mmp_drive <- Foam_cells / (Foam_cells + 50.0)

    dFibrous_cap <- k_Fibro_form * SMC *
                    (1.0 - Fibrous_cap / (Fibrous_cap + 100.0)) -
                    k_cap_degrade * mmp_drive * Fibrous_cap

    dydt <- c(Macrophages = dMacrophages, Foam_cells = dFoam_cells,
              Necrotic_core = dNecrotic_core, Fibrous_cap = dFibrous_cap)
    list(dydt = dydt)
  })
}

#' Compute vascular plaque-derived metrics
compute_plaque_metrics <- function(y) {
  val <- function(name) { v <- y[[name]]; if (is.null(v)) 0 else v }
  Mac   <- val("Macrophages"); Foam  <- val("Foam_cells")
  Necro <- val("Necrotic_core"); Fib   <- val("Fibrous_cap")
  SMC <- Fib / 2.0
  list(vulnerability_index = (Foam + Necro) / (Fib + SMC + 1e-12),
       foam_cell_fraction  = Foam / (Mac + Foam + 1e-12),
       necrotic_fraction   = Necro / (Necro + Fib + 1e-12),
       total_cells         = Mac + Foam,
       plaque_size         = Mac + Foam + Necro + Fib)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
