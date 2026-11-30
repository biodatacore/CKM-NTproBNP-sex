## =====================================================================================================
## 00_download_data.R  --  Get the public raw data and prove it is byte-identical to the CDC/NCHS release
## =====================================================================================================
## WHAT THIS SCRIPT DOES
##   The analysis uses 49 public-use files:
##     * 46 NHANES data files (SAS transport, .xpt) from the 1999-2000, 2001-2002 and 2003-2004 survey cycles, and
##     * the 3 matching public-use NCHS Linked Mortality Files (LMF, fixed-width .dat, deaths through 31 Dec 2019).
##   The list of files, their official download URLs, sizes and SHA256 checksums is in data/raw_files_sha256.csv.
##
##   For every file, the script places an uncompressed copy in data/raw/ and then checks its SHA256 checksum
##   against the shipped list. A matching checksum shows the file is exactly the file CDC/NCHS publishes.
##
## WHERE THE FILES COME FROM (in this order)
##   1. data/raw/<file> already present with the right checksum   -> kept as is (nothing downloaded).
##   2. Download from the official CDC/NCHS URL                     -> default ("auto" mode).
##   3. If the download fails (offline, URL moved), the compressed copy shipped in data/raw_bundled/<file>.gz is
##      unpacked instead. These copies were made from the CDC files and carry the same checksums.
##   Modes (first command-line argument, or environment variable CKM_DATA_MODE):
##     auto      download, fall back to the bundled copy (default)
##     download  download only; fail if CDC is unreachable (use this to re-verify the bundled copies against CDC)
##     bundled   never touch the network; use only data/raw_bundled/
##   Example:  Rscript R/00_download_data.R download
##
## Run from the repository root (the folder that contains run_all.R).
## All data are PUBLIC-USE. No restricted-use NCHS data (e.g. the restricted LMF with exact dates or detailed
## cause of death) are used anywhere in this repository.
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run this script from the repository root (the folder containing run_all.R).")
suppressPackageStartupMessages(library(digest))
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else Sys.getenv("CKM_DATA_MODE", "auto")
stopifnot(mode %in% c("auto", "download", "bundled"))
man <- read.csv("data/raw_files_sha256.csv", stringsAsFactors = FALSE)     # file, cycle, url, bytes, sha256, description
dir.create("data/raw", showWarnings = FALSE, recursive = TRUE)
sha <- function(p) digest(file = p, algo = "sha256")
options(timeout = max(600, getOption("timeout")))                          # large files on slow links

## URL sanity check: every URL must point to an official CDC/NCHS public data location
ok_url <- grepl("^https://wwwn\\.cdc\\.gov/Nchs/Data/Nhanes/Public/(1999|2001|2003)/DataFiles/[A-Z0-9_]+\\.xpt$", man$url) |
          grepl("^https://ftp\\.cdc\\.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_[0-9_]+_MORT_2019_PUBLIC\\.dat$", man$url)
if (!all(ok_url)) stop("Unexpected URL(s) in data/raw_files_sha256.csv: ", paste(man$url[!ok_url], collapse = ", "))
if (!all(basename(man$url) == man$file)) stop("URL basename does not match file name in the manifest.")

status <- character(nrow(man))
for (i in seq_len(nrow(man))) {
  f <- man$file[i]; dest <- file.path("data/raw", f); bund <- file.path("data/raw_bundled", paste0(f, ".gz"))
  if (file.exists(dest) && sha(dest) == man$sha256[i]) { status[i] <- "already present"; next }
  got <- FALSE
  if (mode %in% c("auto", "download")) {
    tmp <- paste0(dest, ".part")
    r <- try(suppressWarnings(utils::download.file(man$url[i], tmp, mode = "wb", quiet = TRUE)), silent = TRUE)
    if (!inherits(r, "try-error") && r == 0 && file.exists(tmp)) {
      if (sha(tmp) == man$sha256[i]) { file.rename(tmp, dest); got <- TRUE; status[i] <- "downloaded from CDC" }
      else { unlink(tmp); message("Checksum MISMATCH for downloaded ", f, " (CDC may have re-released the file).") }
    } else unlink(tmp)
    if (!got && mode == "download") stop("Could not download a verified copy of ", f, " from ", man$url[i])
  }
  if (!got) {                                  # bundled fallback (gzip-compressed copy of the CDC file)
    if (!file.exists(bund)) stop("No bundled copy for ", f, " and download failed.")
    con <- gzfile(bund, "rb"); raw <- readBin(con, "raw", n = man$bytes[i] + 1e6); close(con)
    writeBin(raw, dest); status[i] <- "unpacked from data/raw_bundled"
  }
}
## Final verification of every file (size and SHA256)
chk <- data.frame(file = man$file, source = status, bytes_ok = file.size(file.path("data/raw", man$file)) == man$bytes,
                  sha256_ok = vapply(file.path("data/raw", man$file), sha, "") == man$sha256, row.names = NULL)
print(chk, row.names = FALSE)
if (!all(chk$bytes_ok & chk$sha256_ok)) stop("One or more raw files failed the checksum check (see table above).")
cat(sprintf("\nAll %d raw files present in data/raw and match the published SHA256 checksums.\n", nrow(chk)))
