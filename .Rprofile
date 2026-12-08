# .Rprofile - Project-level R configuration
# Sets up reproducible environment for MR-QSP analysis

# Suppress package startup messages
suppressPackageStartupMessages({
  if (requireNamespace("here", quietly = TRUE)) {
    # Use here for relative path resolution
  }
})

# Set reproducible seed globally
set.seed(20260509)

# Increase max print for data.table
options(datatable.print.topn = 20)
options(datatable.print.class = TRUE)

# Set ggplot2 theme globally
library(ggplot2)
theme_set(theme_bw(base_size = 12))

# Logging configuration
if (requireNamespace("logger", quietly = TRUE)) {
  library(logger)
  log_threshold(INFO)
  log_layout(layout_glue_colors)
}

# CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org"))

message("MR-QSP project environment loaded.")
