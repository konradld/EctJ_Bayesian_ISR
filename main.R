################################################################################
# main.R
#
# Master script for the replication package of
#   Konrad, Vashold and Crespo Cuaresma, "Bayesian Indicator-Saturated
#   Regression", The Econometrics Journal (manuscript MS3830).
#
# Run from the root folder of the package (the folder containing this file):
#   Rscript main.R
# or, in an R session started in that folder: source("main.R")
#
# Every figure of the paper and the Online Appendix is written to output/
# (see the table in README.pdf). Each step writes a log file to output/logs/.
################################################################################

# ---- Options -----------------------------------------------------------------

# Re-estimate the empirical models of Section 4 (scripts/20_emissions_estimation.R,
# about 45 minutes for Figure 4 and 50 minutes for Figure S7 on a laptop). If FALSE,
# Figures 4 and S7 are drawn from the estimation results provided in
# output/emissions/2026-07-21/. Setting this to TRUE overwrites those files.
RERUN_EMISSIONS_ESTIMATION <- FALSE

# Draw Figures S2 and S3 (scripts/12_simulation_figs_S2-S3.R simulates one data
# set per design and estimates BISAM on it; about 7 minutes per figure).
RUN_FIGS_S2_S3 <- TRUE

# The Monte Carlo study itself (scripts/adapted_for_cluster/) was run on a
# computing cluster and is not run by this script. Figures 2, 3, S4, S5 and S6
# are drawn from its results, provided in output/simulation/. See README.pdf for
# how to re-run it.

# ---- Setup -------------------------------------------------------------------

if (!file.exists("main.R") || !dir.exists("scripts")) {
  stop("Please run main.R from the root folder of the replication package.")
}

required <- c("mombf", "dplyr", "stringr", "ggplot2", "forcats", "scales",
              "fixest", "Matrix", "matrixStats", "MatrixModels", "RcppEigen",
              "extraDistr", "invgamma", "mvtnorm", "glmnet", "gets", "getspanel")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Missing R packages: ", paste(missing, collapse = ", "),
       ". See README.pdf, section 'Computational requirements'.")
}
if (as.character(packageVersion("mombf")) != "3.5.4") {
  warning("mombf ", as.character(packageVersion("mombf")), " is installed. ",
          "Install the bundled version 3.5.4 with ",
          "source(\"inst/install_bespoke_mombf_3.5.4.R\") to reproduce the results exactly.")
}

dir.create("output/logs", recursive = TRUE, showWarnings = FALSE)
dir.create("output/simulation", recursive = TRUE, showWarnings = FALSE)
dir.create("output/emissions", recursive = TRUE, showWarnings = FALSE)

# Remove previously generated figures so that every figure is produced by this run
old_figures <- c(list.files("output", pattern = "^figure_.*\\.pdf$", full.names = TRUE),
                 list.files("output/simulation", pattern = "^figure_.*\\.pdf$", full.names = TRUE),
                 list.files("output/emissions", pattern = "^figure_.*\\.pdf$", full.names = TRUE))
invisible(file.remove(old_figures))

rscript <- file.path(R.home("bin"), "Rscript")
timings <- data.frame(step = character(), seconds = numeric())

# Runs one script in a fresh R process; FIGURE selects the figure inside the script.
run_step <- function(script, figure = "") {
  label <- if (nzchar(figure)) sprintf("%s (Figure %s)", basename(script), figure) else basename(script)
  log_file <- file.path("output/logs",
                        sprintf("%s%s.log", tools::file_path_sans_ext(basename(script)),
                                if (nzchar(figure)) paste0("_fig", figure) else ""))
  message(format(Sys.time(), "%H:%M:%S"), "  running ", label, "  (log: ", log_file, ")")
  Sys.setenv(BISAM_FIGURE = figure)
  start <- Sys.time()
  status <- system2(rscript, args = c("--vanilla", shQuote(script)),
                    stdout = log_file, stderr = log_file)
  Sys.unsetenv("BISAM_FIGURE")
  secs <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  timings[nrow(timings) + 1, ] <<- list(label, round(secs, 1))
  if (!identical(status, 0L)) stop(label, " failed; see ", log_file)
}

# ---- Figures 1 and S1: priors ------------------------------------------------
run_step("scripts/00_imom_pdf_fig_1.R")
run_step("scripts/05_prior_rates_fig_S1.R")

# ---- Simulation study: Figures 2, 3, S2-S6 -----------------------------------
run_step("scripts/11_simulation_figs_2-3-S4.R", "2")
run_step("scripts/11_simulation_figs_2-3-S4.R", "3")
run_step("scripts/11_simulation_figs_2-3-S4.R", "S4")
if (RUN_FIGS_S2_S3) {
  run_step("scripts/12_simulation_figs_S2-S3.R", "S2")
  run_step("scripts/12_simulation_figs_S2-S3.R", "S3")
}
run_step("scripts/13_simulation_figs_S5-S6.R", "S5")
run_step("scripts/13_simulation_figs_S5-S6.R", "S6")

# ---- Empirical application: Figures 4 and S7 ---------------------------------
if (RERUN_EMISSIONS_ESTIMATION) {
  run_step("scripts/20_emissions_estimation.R", "4")
  run_step("scripts/20_emissions_estimation.R", "S7")
}
run_step("scripts/21_emissions_figs_4-S7.R", "4")
run_step("scripts/21_emissions_figs_4-S7.R", "S7")

# ---- Summary -----------------------------------------------------------------
print(timings, row.names = FALSE)
writeLines(capture.output(sessionInfo()), "output/logs/sessionInfo.txt")
message("Done. Figures are in output/, output/simulation/ and output/emissions/.")
