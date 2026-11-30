## =====================================================================================================
## run_all.R  --  Reproduce every result, table and figure from scratch, in order
## =====================================================================================================
## Usage (from the repository root, i.e. the folder containing this file):
##     Rscript run_all.R            # data mode "auto": download from CDC/NCHS, fall back to bundled copies
##     Rscript run_all.R bundled    # offline: use only the compressed copies in data/raw_bundled/
##     Rscript run_all.R download   # insist on fresh CDC/NCHS downloads (re-verifies the bundled copies)
## Each step writes a log to output/logs/. Almost all of the runtime is the 500 bootstrap replicates in
## steps 2 and 3 (see README for timings).
## Afterwards, run the check:  Rscript tests/verify_results.R
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run from the repository root (the folder containing run_all.R).")
args <- commandArgs(trailingOnly = TRUE)
Sys.setenv(CKM_DATA_MODE = if (length(args) >= 1) args[1] else "auto")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")          # R >= 3.6 defaults, stated explicitly
dir.create("output/logs", recursive = TRUE, showWarnings = FALSE)
steps <- c("R/00_download_data.R",     # get raw public files, verify SHA256
           "R/01_prepare_analytic.R",  # build the analytic file (CKM staging, exposure, outcomes)
           "R/02_analysis.R",          # main estimates (prevalence, CIF, Cox, thresholds, menopause/HT)
           "R/03_supplement.R",        # fully sex-interacted Cox test, age-specific/standardized CIF
           "R/04_figure.R",            # Figure 1
           "R/05_tables.R")            # Tables 1-5
for (s in steps) {
  t0 <- Sys.time(); log <- file.path("output/logs", sub("\\.R$", "_log.txt", basename(s)))
  cat(sprintf("[%s] running %s ... ", format(t0, "%H:%M:%S"), s))
  zz <- file(log, open = "wt"); sink(zz); sink(zz, type = "message")
  res <- try(source(s, local = new.env(), echo = FALSE, print.eval = TRUE), silent = TRUE)
  sink(type = "message"); sink(); close(zz)
  if (inherits(res, "try-error")) { cat("FAILED\n"); cat(readLines(log), sep = "\n"); stop(s, " failed: ", res) }
  cat(sprintf("done in %.1f min (log: %s)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), log))
}
writeLines(capture.output(sessionInfo()), "output/logs/sessionInfo.txt")
cat("\nAll steps finished. Outputs: output/*.rds, figures/, tables/tables.md\nNext: Rscript tests/verify_results.R\n")
