# Check available Stan backends and hardware
cat("=== Stan Backend Check ===\n")

# Check rstan
has_rstan <- requireNamespace("rstan", quietly = TRUE)
cat("rstan:", has_rstan, "\n")
if (has_rstan) {
  cat("  rstan version:", as.character(packageVersion("rstan")), "\n")
}

# Check cmdstanr
has_cmdstanr <- requireNamespace("cmdstanr", quietly = TRUE)
cat("cmdstanr:", has_cmdstanr, "\n")
if (has_cmdstanr) {
  cat("  cmdstanr version:", as.character(packageVersion("cmdstanr")), "\n")
  # Check if cmdstan is installed
  cmdstan_path <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)
  cat("  CmdStan path:", if (is.null(cmdstan_path)) "NOT INSTALLED" else cmdstan_path, "\n")
}

# Check parallel cores
cat("\nParallel cores:", parallel::detectCores(logical = TRUE), "(logical)\n")
cat("Physical cores:", parallel::detectCores(logical = FALSE), "\n")

# Check OpenCL/GPU
has_opencl <- tryCatch({
  if (has_cmdstanr) {
    # Check if cmdstan was compiled with OpenCL
    makefile <- file.path(cmdstanr::cmdstan_path(), "makefile")
    if (file.exists(makefile)) {
      lines <- readLines(makefile)
      any(grepl("OPENCL", lines, ignore.case = TRUE))
    } else FALSE
  } else FALSE
}, error = function(e) FALSE)
cat("OpenCL GPU support:", has_opencl, "\n")

# Check libtorch (alternative GPU backend)
has_torch <- requireNamespace("torch", quietly = TRUE)
cat("torch (R):", has_torch, "\n")

cat("\nRecommended backend: ")
if (has_cmdstanr && !is.null(cmdstanr::cmdstan_path())) {
  cat("cmdstanr (fastest, supports within-chain parallelism)\n")
} else if (has_rstan) {
  cat("rstan (available, supports parallel chains)\n")
} else {
  cat("NONE AVAILABLE — will implement simple MCMC in R\n")
}
