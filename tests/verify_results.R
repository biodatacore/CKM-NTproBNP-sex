## =====================================================================================================
## tests/verify_results.R  --  Check that the regenerated outputs reproduce every reported number
## =====================================================================================================
## Run from the repository root after run_all.R:   Rscript tests/verify_results.R
##
## Three checks (plus an informational figure checksum):
##  1. LETTER + FIGURE NUMBERS. tests/expected_results.csv lists every numeric result stated in the research
##     letter text and plotted in Figure 1, as printed (rounded). For each, `expr` is evaluated on the regenerated
##     results and compared with the printed value: PASS if |regenerated - printed| <= half a unit in the last
##     printed decimal (i.e. the regenerated value rounds to the printed one; 1e-9 slack for floating point).
##     check = "less_than" rows test a verbal statement such as "less than half".
##  2. TABLE NUMBERS. Every number in the regenerated tables/tables.md is compared, in order, with the same
##     number in the reference copy tests/expected_tables.md (identical printed value required).
##  3. ANALYTIC FILE. The regenerated output/analytic.rds is compared, column by column, with the shipped
##     derived file data/derived/ckm_ntprobnp_analytic.csv.
## Prints PASS/FAIL per number, writes output/verification_report.csv, and exits with status 1 on any FAIL.
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run from the repository root (the folder containing run_all.R).")
r <- readRDS("output/main_results.rds"); s <- readRDS("output/supplement_results.rds"); d <- readRDS("output/analytic.rds")
rep <- list()

## ---- 1. letter and figure numbers ----
ex <- read.csv("tests/expected_results.csv", stringsAsFactors = FALSE, colClasses = c(reported = "character"))
cat("==== 1. Numbers reported in the letter text and Figure 1 ====\n")
for (i in seq_len(nrow(ex))) {
  v <- tryCatch(as.numeric(eval(parse(text = ex$expr[i]))), error = function(e) NA_real_)
  rv <- as.numeric(ex$reported[i]); tol <- 0.5 * 10^(-ex$decimals[i]) + 1e-9
  ok <- length(v) == 1 && !is.na(v) && if (ex$check[i] == "less_than") v < rv else abs(v - rv) <= tol
  cat(sprintf("%-4s %-5s %-70s reported %-7s regenerated %s\n", ex$id[i], if (ok) "PASS" else "FAIL",
              substr(paste0("[", ex$section[i], "] ", ex$quantity[i]), 1, 70), ex$reported[i],
              if (length(v) == 1) formatC(v, digits = 6, format = "fg") else "NA"))
  rep[[length(rep) + 1]] <- data.frame(check = "letter/figure", id = ex$id[i], item = ex$quantity[i], expected = ex$reported[i],
                                       regenerated = if (length(v) == 1) as.character(signif(v, 8)) else NA, result = if (ok) "PASS" else "FAIL")
}

## ---- 2. table numbers ----
cat("\n==== 2. Numbers in Tables 1-5 (tables/tables.md vs tests/expected_tables.md) ====\n")
num_re <- "-?[0-9]+(\\.[0-9]+)?"
tok <- function(f) { L <- readLines(f, encoding = "UTF-8"); L <- gsub("\u2013", " - ", L)   # en dash used inside CIs
  do.call(rbind, lapply(seq_along(L), function(j) { m <- regmatches(L[j], gregexpr(num_re, L[j]))[[1]]
    if (length(m)) data.frame(line = j, value = m, context = substr(L[j], 1, 60)) else NULL })) }
gt <- tok("tables/tables.md"); et <- tok("tests/expected_tables.md")
if (nrow(gt) != nrow(et)) cat(sprintf("FAIL table number count differs: regenerated %d vs expected %d\n", nrow(gt), nrow(et)))
n <- min(nrow(gt), nrow(et))
for (j in seq_len(n)) { ok <- gt$value[j] == et$value[j]
  cat(sprintf("T%04d %-5s line %-3d expected %-9s regenerated %-9s | %s\n", j, if (ok) "PASS" else "FAIL", et$line[j], et$value[j], gt$value[j], et$context[j]))
  rep[[length(rep) + 1]] <- data.frame(check = "tables", id = sprintf("T%04d", j), item = et$context[j], expected = et$value[j], regenerated = gt$value[j], result = if (ok) "PASS" else "FAIL") }
if (nrow(gt) != nrow(et)) rep[[length(rep) + 1]] <- data.frame(check = "tables", id = "Tcount", item = "count of numbers", expected = nrow(et), regenerated = nrow(gt), result = "FAIL")

## ---- 3. analytic file ----
cat("\n==== 3. Regenerated analytic file vs shipped data/derived/ckm_ntprobnp_analytic.csv ====\n")
sh <- read.csv("data/derived/ckm_ntprobnp_analytic.csv", stringsAsFactors = FALSE)
same <- function(a, b) { if (is.factor(a)) a <- as.character(a); if (is.logical(b) || is.logical(a)) { a <- as.logical(a); b <- as.logical(b) }
  if (is.numeric(a) && is.numeric(b)) isTRUE(all.equal(a, b, tolerance = 1e-12, check.attributes = FALSE)) else identical(as.character(a), as.character(b)) }
ok3 <- nrow(sh) == nrow(d) && identical(names(sh), names(d)) && all(vapply(names(d), function(v) same(d[[v]], sh[[v]]), TRUE))
cat(sprintf("%-5s analytic file: %d rows x %d columns\n", if (ok3) "PASS" else "FAIL", nrow(d), ncol(d)))
rep[[length(rep) + 1]] <- data.frame(check = "analytic file", id = "A1", item = "output/analytic.rds equals data/derived/ckm_ntprobnp_analytic.csv", expected = "identical", regenerated = if (ok3) "identical" else "differs", result = if (ok3) "PASS" else "FAIL")

## ---- 4. Figure 1 (informational) ----
## The plotted values are checked in section 1 (ids F01-F30). Byte-identical PNG output also depends on the
## graphics stack (ragg, system fonts), so a different checksum here is reported as INFO, not as a failure.
cat("\n==== 4. Figure 1 PNG checksum (informational) ====\n")
if (file.exists("figures/figure1_ntprobnp_upstaging.png")) {
  same_png <- digest::digest(file = "figures/figure1_ntprobnp_upstaging.png", algo = "sha256") == readLines("tests/expected_figure1_png_sha256.txt")[1]
  cat(if (same_png) "INFO  PNG is byte-identical to the reference figure\n" else "INFO  PNG differs byte-wise from the reference (fonts/graphics library); plotted values were checked above\n")
} else rep[[length(rep) + 1]] <- data.frame(check = "figure", id = "FIG", item = "figures/figure1_ntprobnp_upstaging.png exists", expected = "exists", regenerated = "missing", result = "FAIL")

rep <- do.call(rbind, rep); write.csv(rep, "output/verification_report.csv", row.names = FALSE)
cat("\n==== SUMMARY ====\n"); print(table(rep$check, rep$result))
nf <- sum(rep$result == "FAIL")
cat(sprintf("\n%d checks: %d PASS, %d FAIL\n", nrow(rep), sum(rep$result == "PASS"), nf))
if (nf > 0) { cat("FAILED items:\n"); print(rep[rep$result == "FAIL", ], row.names = FALSE); quit(status = 1) }
cat("ALL CHECKS PASSED\n")
