## =====================================================================================================
## 01_prepare_analytic.R  --  Build the person-level analytic file from the raw public NHANES + LMF files
## =====================================================================================================
## INPUT   data/raw/*.xpt and data/raw/*.dat (put there and checksum-verified by R/00_download_data.R)
##         data/reference/prevent_base10_total_cvd_coefficients.csv (published AHA PREVENT base-model coefficients)
## OUTPUT  output/analytic.rds                           (used by all later scripts)
##         output/01_prepare_log.txt                     (sample counts, written by run_all.R)
##
## BACKGROUND FOR A NEW ANALYST
##   * NHANES (National Health and Nutrition Examination Survey) is a nationally representative US survey run in
##     2-year cycles. Each participant has an ID (SEQN) that links all files within a cycle. We use the
##     1999-2000, 2001-2002 and 2003-2004 cycles because NT-proBNP was measured only in stored ("surplus") serum
##     from these cycles (file SSBNP_A, Roche Elecsys proBNP assay).
##   * The public-use Linked Mortality File (LMF) links participants to the National Death Index through
##     31 December 2019. It gives vital status, months of follow-up from the examination, and the underlying
##     cause of death grouped into 10 "leading causes" (UCOD_LEADING).
##   * CKM = cardiovascular-kidney-metabolic syndrome. The 2023 AHA presidential advisory (and the 2026
##     guideline) define stages 0-4:
##        stage 0  no CKM risk factors
##        stage 1  excess or dysfunctional adiposity (overweight/obesity, large waist, or prediabetes)
##        stage 2  metabolic risk factors (high triglycerides, hypertension, metabolic syndrome, diabetes) or
##                 moderate-to-high-risk chronic kidney disease (CKD)
##        stage 3  subclinical CVD, very-high-risk CKD, or high predicted 10-year CVD risk (PREVENT >= 20%)
##        stage 4  clinical CVD (self-reported coronary heart disease, angina, heart attack, stroke, heart failure)
##     The research question is: if NT-proBNP >= 125 pg/mL (a marker of subclinical heart failure) is used on its
##     own to move people from stage 1 or 2 up to stage 3 ("upstaging"), how does this play out in women vs men?
##     We therefore stage everyone WITHOUT any biomarker of subclinical disease, keep people in stages 0-2, and
##     then apply the NT-proBNP rule.
##
## The derivations below reproduce, line for line, the variable definitions used for the reported results.
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run this script from the repository root (the folder containing run_all.R).")
suppressPackageStartupMessages({ library(haven); library(dplyr) })
RAW <- "data/raw"

## ---- small helpers ---------------------------------------------------------------------------------
## read an .xpt file and drop SAS labels/formats so every column is a plain numeric/character vector
rx <- function(f) { x <- as.data.frame(read_xpt(file.path(RAW, paste0(f, ".xpt"))))
  for (v in names(x)) attributes(x[[v]]) <- NULL; x }
## return a column if it exists in this cycle's file, otherwise NA (variable names change across cycles)
pick <- function(d, v) if (!is.null(d) && v %in% names(d)) d[[v]] else rep(NA, if (is.null(d)) 0 else nrow(d))
## Read the public-use 2019 LMF (fixed width). Column positions follow the NCHS-supplied read-in program:
##   1-6 SEQN; 15 ELIGSTAT (1 = eligible for linkage); 16 MORTSTAT (0 alive, 1 deceased);
##   17-19 UCOD_LEADING (001 heart disease, 002 cancer, 005 cerebrovascular, ...);
##   43-45 PERMTH_INT (months from interview); 46-48 PERMTH_EXM (months from the MEC examination).
read_lmf <- function(path) {
  x <- sub("\r$", "", readLines(path)); x <- formatC(x, width = 48, flag = "-")
  g <- function(a, b) trimws(substr(x, a, b)); num <- function(v) suppressWarnings(as.integer(ifelse(v %in% c("", "."), NA, v)))
  data.frame(SEQN = num(g(1, 6)), eligstat = num(g(15, 15)), mortstat = num(g(16, 16)),
             ucod_leading = ifelse(g(17, 19) %in% c("", "."), NA, sprintf("%03d", num(g(17, 19)))),
             permth_int = num(g(43, 45)), permth_exm = num(g(46, 48)), stringsAsFactors = FALSE) }

## File names differ by cycle: no suffix = 1999-2000, _B = 2001-2002, _C = 2003-2004
cyc <- data.frame(suf = c("", "_B", "_C"), start = c(1999, 2001, 2003), stringsAsFactors = FALSE)
lip_file  <- c(`1999` = "LAB13",   `2001` = "L13_B",   `2003` = "L13_C")       # total + HDL cholesterol
hdl_var   <- c(`1999` = "LBDHDL",  `2001` = "LBDHDL",  `2003` = "LBXHDD")      # HDL variable name changes in 2003-04
fast_file <- c(`1999` = "LAB13AM", `2001` = "L13AM_B", `2003` = "L13AM_C")     # triglycerides (morning fasting subsample)
bio_file  <- c(`1999` = "LAB18",   `2001` = "L40_B",   `2003` = "L40_C")       # serum creatinine
ghb_file  <- c(`1999` = "LAB10",   `2001` = "L10_B",   `2003` = "L10_C")       # HbA1c
glu_file  <- c(`1999` = "LAB10AM", `2001` = "L10AM_B", `2003` = "L10AM_C")     # fasting plasma glucose
alb_file  <- c(`1999` = "LAB16",   `2001` = "L16_B",   `2003` = "L16_C")       # urine albumin and creatinine
## Statins: generic name containing "VASTATIN", or one of these Multum drug IDs (HMG-CoA reductase inhibitors
## and fixed-dose combinations). Statin use is an input to the PREVENT risk equation.
statin_ids <- c("d00280","d00348","d00746","d03183","d04105","d04140","d04851","d07637","d04787","d05048","d05348","d07110","d07805")

## ---- 1. one row per NHANES participant, per cycle --------------------------------------------------
one <- function(suf, start) {
  y <- as.character(start)
  demo <- rx(paste0("DEMO", suf))
  ## demographics, exam status, pregnancy, survey design variables (PSU and stratum) and MEC exam weights
  d <- data.frame(SEQN = demo$SEQN, cycle = start, sex = demo$RIAGENDR, age = demo$RIDAGEYR, race = demo$RIDRETH1,
                  preg = pick(demo, "RIDEXPRG"), WTMEC2YR = demo$WTMEC2YR, WTMEC4YR = pick(demo, "WTMEC4YR"),
                  SDMVPSU = demo$SDMVPSU, SDMVSTRA = demo$SDMVSTRA, ridstatr = demo$RIDSTATR)
  d <- left_join(d, read_lmf(file.path(RAW, sprintf("NHANES_%d_%d_MORT_2019_PUBLIC.dat", start, start + 1))), by = "SEQN")
  ## lipids (mg/dL)
  t <- rx(lip_file[y]); d <- left_join(d, data.frame(SEQN = t$SEQN, tc = t$LBXTC, hdl = t[[hdl_var[y]]]), by = "SEQN")
  ## triglycerides (mg/dL) from the morning fasting subsample (missing for people not in that subsample)
  ff <- rx(fast_file[y]); d <- left_join(d, data.frame(SEQN = ff$SEQN, tg = ff$LBXTR), by = "SEQN")
  ## prescription medications: statin use = any statin reported
  r <- rx(paste0("RXQ_RX", suf))
  nm <- if ("RXD240B" %in% names(r)) r$RXD240B else r$RXDDRUG
  r <- data.frame(SEQN = r$SEQN, nm = toupper(ifelse(is.na(nm), "", nm)), id = r$RXDDRGID, stringsAsFactors = FALSE)
  st <- unique(r$SEQN[grepl("VASTATIN", r$nm) | r$id %in% statin_ids])
  d$statin <- as.integer(d$SEQN %in% st)
  ## body measures: BMI (kg/m2) and waist circumference (cm)
  bmx <- rx(paste0("BMX", suf)); i <- match(d$SEQN, bmx$SEQN); d$bmi <- bmx$BMXBMI[i]; d$waist <- bmx$BMXWAIST[i]
  ## smoking: never (<100 cigarettes in life), former, current (every day / some days)
  smq <- rx(paste0("SMQ", suf)); i <- match(d$SEQN, smq$SEQN); s20 <- smq$SMQ020[i]; s40 <- smq$SMQ040[i]
  d$smoke <- ifelse(s20 %in% 2, "Never", ifelse(s20 %in% 1 & s40 %in% 3, "Former", ifelse(s20 %in% 1 & s40 %in% c(1, 2), "Current", NA)))
  ## diabetes questionnaire: told by doctor, insulin, diabetes pills
  diq <- rx(paste0("DIQ", suf)); i <- match(d$SEQN, diq$SEQN)
  d$dm_told <- diq$DIQ010[i]; d$dm_ins <- pick(diq, "DIQ050")[i]; d$dm_pill <- pick(diq, "DIQ070")[i]
  gh <- rx(ghb_file[y]); d$hba1c <- gh$LBXGH[match(d$SEQN, gh$SEQN)]
  ## self-reported clinical CVD: heart failure (B), coronary heart disease (C), angina (D), heart attack (E), stroke (F)
  mcq <- rx(paste0("MCQ", suf)); i <- match(d$SEQN, mcq$SEQN)
  for (v in c("MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F")) d[[v]] <- mcq[[v]][i]
  ## currently taking prescribed medicine for high blood pressure
  bpq <- rx(paste0("BPQ", suf)); d$BPQ050A <- pick(bpq, "BPQ050A")[match(d$SEQN, bpq$SEQN)]
  ## examined blood pressure: mean of up to 4 readings; diastolic 0 treated as missing
  bpx <- rx(paste0("BPX", suf)); i <- match(d$SEQN, bpx$SEQN)
  sy <- as.matrix(bpx[i, intersect(paste0("BPXSY", 1:4), names(bpx))]); di <- as.matrix(bpx[i, intersect(paste0("BPXDI", 1:4), names(bpx))])
  di[di == 0] <- NA; d$sbp <- rowMeans(sy, na.rm = TRUE); d$dbp <- rowMeans(di, na.rm = TRUE); d$sbp[is.nan(d$sbp)] <- NA; d$dbp[is.nan(d$dbp)] <- NA
  ## serum creatinine (mg/dL); 1999-2000 values are re-calibrated with the CDC-recommended equation
  bio <- rx(bio_file[y]); i <- match(d$SEQN, bio$SEQN)
  cr <- if ("LBXSCR" %in% names(bio)) bio$LBXSCR[i] else bio$LBDSCR[i]
  if (start == 1999) cr <- 1.013 * cr + 0.147
  d$scr <- cr
  ## menopause (women): reason for no period in the past 12 months = menopause -> postmenopausal;
  ## had a period in the past 12 months -> premenopausal; otherwise unknown
  rh <- rx(paste0("RHQ", suf)); i <- match(d$SEQN, rh$SEQN)
  if (start <= 2001) { per <- rh$RHQ030[i]; rs <- rh$RHQ040[i]
    reason <- c(`1`="pregnant",`2`="breastfeeding",`3`="pregnant past yr",`4`="irregular",`5`="menopause",`6`="medical/treatment")[as.character(rs)]
  } else { per <- rh$RHQ031[i]; rs <- rh$RHD042[i]
    reason <- c(`1`="pregnant",`2`="breastfeeding",`7`="menopause/hysterectomy",`8`="medical/treatment",`9`="other")[as.character(rs)] }
  d$postmeno <- ifelse(d$sex == 2, ifelse(reason %in% c("menopause", "menopause/hysterectomy"), 1L, ifelse(per %in% 1, 0L, NA_integer_)), NA_integer_)
  ## current female hormone therapy (HT): ever used (RHQ540) and any "now using" item (RHQ558/566/574/584/600)
  nowv <- intersect(c("RHQ558", "RHQ566", "RHQ574", "RHQ584", "RHQ600"), names(rh))
  now <- apply(rh[, nowv, drop = FALSE], 1, function(z) any(z %in% 1))
  d$ht_now <- ifelse(now, 1L, ifelse(rh$RHQ540 %in% c(1, 2), 0L, NA))[i]
  ## fasting plasma glucose (mg/dL), morning subsample
  g <- rx(glu_file[y]); d$fpg <- g$LBXGLU[match(d$SEQN, g$SEQN)]
  ## urine albumin-to-creatinine ratio (mg/g) = albumin (mg/L) / creatinine (mg/dL) x 100
  u <- rx(alb_file[y]); ua <- ifelse(u$URXUCR > 0, u$URXUMA / u$URXUCR * 100, NA); d$uacr <- ua[match(d$SEQN, u$SEQN)]
  d }
all <- bind_rows(lapply(seq_len(nrow(cyc)), function(k) one(cyc$suf[k], cyc$start[k])))

## ---- 2. NT-proBNP and its subsample weight ----------------------------------------------------------
## SSBNP_A holds NT-proBNP (SSBNP, pg/mL) for the surplus-sera subsample of all three cycles, with two weights:
##   WTSSCB4Y for 1999-2002 participants (a 4-year weight) and WTSSCB2Y for 2003-2004 participants (a 2-year weight).
## NCHS rule for combining cycles: a weight covering k of the K pooled 2-year cycles is multiplied by k/K.
## Here K = 3 cycles, so 1999-2002 weights x 2/3 and 2003-2004 weights x 1/3. The result (w_bnp) makes the
## subsample represent the average US adult population over 1999-2004.
bn <- rx("SSBNP_A")
all$ntprobnp <- bn$SSBNP[match(all$SEQN, bn$SEQN)]
wbn <- with(bn, ifelse(!is.na(WTSSCB4Y), WTSSCB4Y * 2 / 3, WTSSCB2Y / 3)); all$w_bnp <- wbn[match(all$SEQN, bn$SEQN)]

## ---- 3. derived covariates and outcomes -------------------------------------------------------------
all <- all %>% mutate(
  female = as.integer(sex == 2), Sex = factor(ifelse(sex == 2, "Female", "Male"), levels = c("Male", "Female")),
  ## MEC examination weight (only used to define who was examined; w_mec > 0)
  w_mec = ifelse(cycle <= 2001, WTMEC4YR * 2 / 10, WTMEC2YR / 10),
  ## race/ethnicity (RIDRETH1): Mexican American + other Hispanic = Hispanic; NH = non-Hispanic
  race4 = factor(c(`1`="Hispanic",`2`="Hispanic",`3`="NH White",`4`="NH Black",`5`="Other")[as.character(race)], levels = c("NH White","NH Black","Hispanic","Other")),
  smoke = factor(smoke, levels = c("Never", "Former", "Current")),
  ## diabetes: told by a doctor, insulin, diabetes pills, or HbA1c >= 6.5%
  diabetes = as.integer(dm_told %in% 1 | dm_ins %in% 1 | dm_pill %in% 1 | (hba1c >= 6.5 & !is.na(hba1c))),
  ## clinical CVD at baseline (defines CKM stage 4, which is outside the analytic population)
  prior_cvd = as.integer(MCQ160C %in% 1 | MCQ160D %in% 1 | MCQ160E %in% 1 | MCQ160F %in% 1 | MCQ160B %in% 1),
  ## eGFR (mL/min/1.73 m2): CKD-EPI 2021 race-free creatinine equation
  egfr = { k <- ifelse(female == 1, 0.7, 0.9); a <- ifelse(female == 1, -0.241, -0.302)
           142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^(-1.2) * 0.9938^age * ifelse(female == 1, 1.012, 1) },
  bpmed = as.integer(BPQ050A %in% 1),
  meno = factor(ifelse(female == 0, "Men", ifelse(postmeno %in% 1, "Postmenopausal", ifelse(postmeno %in% 0, "Premenopausal", "Unknown")))),
  ## mortality (public-use LMF): time from the MEC exam in years; event indicators by underlying cause
  ##   CVD death = UCOD_LEADING 001 (diseases of heart) or 005 (cerebrovascular diseases); cancer = 002
  time_yr = permth_exm / 12,
  d_all = as.integer(mortstat %in% 1),
  d_cvd = as.integer(mortstat %in% 1 & ucod_leading %in% c("001", "005")),
  d_cancer = as.integer(mortstat %in% 1 & ucod_leading %in% "002"))
## Base eligibility: adults >= 20 y, examined in the mobile examination center (MEC) with a positive weight,
## not pregnant, eligible for mortality linkage, with follow-up time > 0
all$elig <- with(all, age >= 20 & ridstatr == 2 & !is.na(w_mec) & w_mec > 0 & !(preg %in% 1) & eligstat %in% 1 & !is.na(permth_exm) & permth_exm > 0)

## ---- 4. CKM staging (advisory Table 1; stage-3 risk threshold and KDIGO categories per the 2026 guideline) ----
## 4a. PREVENT base model, 10-year total CVD risk (ages 30-79). Inputs are bounded to the ranges the equation
##     supports (calculation only). Used only for the stage-3 "PREVENT >= 20%" criterion.
PCO <- read.csv("data/reference/prevent_base10_total_cvd_coefficients.csv")
prevent10 <- function(female, age, tc, hdl, sbp, dm, smoking, egfr, bp_tx, statin) {
  nh <- (tc - hdl) * 0.02586 - 3.5; hd <- (hdl * 0.02586 - 1.3) / 0.3; a <- (age - 55) / 10        # mg/dL -> mmol/L, centred
  s1 <- (pmin(sbp, 110) - 110) / 20; s2 <- (pmax(sbp, 110) - 130) / 20; e1 <- (pmin(egfr, 60) - 60) / -15; e2 <- (pmax(egfr, 60) - 90) / -15
  X <- cbind(age = a, non_hdl_c = nh, hdl_c = hd, sbp_lt_110 = s1, sbp_gte_110 = s2, dm = dm, smoking = smoking, bmi_lt_30 = 0, bmi_gte_30 = 0,
    egfr_lt_60 = e1, egfr_gte_60 = e2, bp_tx = bp_tx, statin = statin, bp_tx_sbp_gte_110 = bp_tx * s2, statin_non_hdl_c = statin * nh,
    age_non_hdl_c = a * nh, age_hdl_c = a * hd, age_sbp_gte_110 = a * s2, age_dm = a * dm, age_smoking = a * smoking, age_bmi_gte_30 = 0, age_egfr_lt_60 = a * e1, const = 1)
  bf <- PCO$female_total_cvd[match(colnames(X), PCO$term)]; bm <- PCO$male_total_cvd[match(colnames(X), PCO$term)]
  lo <- ifelse(female == 1, X %*% bf, X %*% bm); as.numeric(plogis(lo)) }
bnd <- function(x, lo, hi) pmin(pmax(x, lo), hi)
all$prevent_ok <- with(all, age >= 30 & age <= 79 & !is.na(tc) & !is.na(hdl) & !is.na(sbp) & !is.na(egfr) & !is.na(smoke) & !is.na(diabetes))
all$prevent10 <- with(all, ifelse(prevent_ok, prevent10(female = female, age = age, tc = bnd(tc, 130, 320), hdl = bnd(hdl, 20, 100),
  sbp = bnd(sbp, 90, 200), dm = diabetes, smoking = as.integer(smoke == "Current"), egfr = bnd(egfr, 15, 140), bp_tx = bpmed, statin = statin), NA))
## 4b. KDIGO CKD risk from eGFR (G categories) and UACR (A categories):
##     very high = G4-G5, G3a with A3, G3b with A2-A3            -> CKM stage 3
##     moderate/high = G1-G2 with A2-A3, G3a with A1-A2, G3b with A1 -> CKM stage 2
##     eGFR 45-59 or 30-44 with UACR missing is counted at least moderate-to-high (eGFR < 60 alone qualifies)
kdigo <- function(egfr, uacr) {
  G <- cut(egfr, c(-Inf, 15, 30, 45, 60, 90, Inf), right = FALSE, labels = c("G5","G4","G3b","G3a","G2","G1"))
  A <- cut(uacr, c(-Inf, 30, 300, Inf), right = FALSE, labels = c("A1","A2","A3"))
  g <- as.character(G); a <- as.character(A)
  vhigh <- g %in% c("G4","G5") | (g == "G3a" & a %in% "A3") | (g == "G3b" & a %in% c("A2","A3"))
  modhigh <- !vhigh & ((g %in% c("G1","G2") & a %in% c("A2","A3")) | (g == "G3a" & a %in% c("A1","A2", NA)) | (g == "G3b" & a %in% c("A1", NA)))
  ifelse(vhigh, "very_high", ifelse(modhigh, "mod_high", ifelse(is.na(g) & is.na(a), NA, "low"))) }
all$kdigo_cr <- kdigo(all$egfr, all$uacr)
## 4c. CKM components (a missing component counts as absent)
all <- all %>% mutate(
  ## stage 1: excess adiposity = BMI >= 25 or waist >= 88 cm (women) / >= 102 cm (men). The 1999-2004 race
  ##          variable has no Asian category, so the non-Asian cutoffs are used for everyone.
  adip_conv = as.integer((bmi >= 25 & !is.na(bmi)) | (!is.na(waist) & waist >= ifelse(female == 1, 88, 102))),
  ## stage 1: prediabetes = fasting glucose 100-125 mg/dL or HbA1c 5.7-6.4%
  prediab = as.integer((!is.na(fpg) & fpg >= 100 & fpg < 126) | (!is.na(hba1c) & hba1c >= 5.7 & hba1c < 6.5)),
  ## stage 2: hypertension = SBP >= 130 or DBP >= 80 mm Hg, or on BP medication
  htn130 = as.integer((!is.na(sbp) & sbp >= 130) | (!is.na(dbp) & dbp >= 80) | bpmed %in% 1),
  ## stage 2: triglycerides >= 135 mg/dL
  tg135 = as.integer(!is.na(tg) & tg >= 135),
  ## stage 2: diabetes (as above, or fasting glucose >= 126 mg/dL)
  dm_ckm = as.integer(diabetes %in% 1 | (!is.na(fpg) & fpg >= 126)),
  ## stage 2: metabolic syndrome = >= 3 of: large waist, low HDL (<50 women / <40 men), TG >= 150, hypertension, FPG >= 100
  mets_n = (!is.na(waist) & waist >= ifelse(female == 1, 88, 102)) + (!is.na(hdl) & hdl < ifelse(female == 1, 50, 40)) + (!is.na(tg) & tg >= 150) +
           htn130 + (!is.na(fpg) & fpg >= 100),
  mets = as.integer(mets_n >= 3))
## 4d. stage = highest stage whose criteria are met. Subclinical CVD (NT-proBNP, troponin, ABI) is deliberately
##     NOT used here: NT-proBNP is the exposure that is applied afterwards.
stage_ckm <- function(d, kd, adip) {
  s4 <- d$prior_cvd %in% 1
  s3 <- kd %in% "very_high" | (!is.na(d$prevent10) & d$prevent10 >= 0.20)
  s2 <- d$tg135 %in% 1 | d$htn130 %in% 1 | d$mets %in% 1 | d$dm_ckm %in% 1 | kd %in% "mod_high"
  s1 <- adip %in% 1 | d$prediab %in% 1
  ifelse(s4, 4L, ifelse(s3, 3L, ifelse(s2, 2L, ifelse(s1, 1L, 0L)))) }
all$ckm <- stage_ckm(all, all$kdigo_cr, all$adip_conv)
## staging is considered complete when BMI or waist, SBP, HbA1c, eGFR and HDL are all measured
all$ckm_ok <- with(all, (!is.na(bmi) | !is.na(waist)) & !is.na(sbp) & !is.na(hba1c) & !is.na(egfr) & !is.na(hdl))

## ---- 5. analysis population and exposure ------------------------------------------------------------
d <- all[all$elig, ]
## design universe: everyone in the NT-proBNP subsample (positive subsample weight). Keeping all of them in the
## survey design (and selecting the analytic group as a "domain") gives correct standard errors.
d$in_sub <- !is.na(d$w_bnp) & d$w_bnp > 0
## analytic domain: NT-proBNP measured, staging complete, CKM stage 0-2, race/ethnicity and follow-up known
d$an <- d$in_sub & !is.na(d$ntprobnp) & d$ckm_ok & d$ckm <= 2 & !is.na(d$race4) & !is.na(d$time_yr)
d$agegrp <- cut(d$age, c(-Inf, 50, 65, Inf), right = FALSE, labels = c("<50", "50-64", ">=65"))
d$np125 <- as.integer(d$ntprobnp >= 125)
## PRIMARY EXPOSURE ("upstaged"): stage 1 or 2 AND NT-proBNP >= 125 pg/mL (one sex-neutral threshold).
## Stage 0 cannot be upstaged: in the CKM framework subclinical CVD defines stage 3 only in people who already
## have adiposity, metabolic risk factors or CKD.
d$up <- as.integer(d$ckm %in% 1:2 & d$np125 == 1)
## sensitivity exposure: stage 0 with NT-proBNP >= 125 also counted
d$up_any0 <- d$np125
## competing-risk event type: 0 alive (censored 31 Dec 2019), 1 CVD death, 2 cancer death, 3 other death
d$d_other <- as.integer(d$d_all == 1 & d$d_cvd == 0 & d$d_cancer == 0)
d$st3 <- ifelse(d$d_cvd == 1, 1L, ifelse(d$d_cancer == 1, 2L, ifelse(d$d_all == 1, 3L, 0L)))
## healthy reference group for sex-specific NT-proBNP cutoffs: stage 0, no CVD, eGFR >= 60, UACR < 30 (or missing)
d$ref_healthy <- d$an & d$ckm == 0 & d$prior_cvd %in% 0 & !is.na(d$egfr) & d$egfr >= 60 & (is.na(d$uacr) | d$uacr < 30)

keep <- c("SEQN", "cycle", "SDMVPSU", "SDMVSTRA", "w_bnp", "in_sub", "an", "age", "agegrp", "female", "Sex", "race4",
  "bmi", "waist", "sbp", "dbp", "bpmed", "hba1c", "fpg", "tc", "hdl", "tg", "smoke", "diabetes", "statin", "scr", "egfr", "uacr",
  "prior_cvd", "prevent10", "kdigo_cr", "adip_conv", "prediab", "htn130", "tg135", "dm_ckm", "mets", "ckm", "ckm_ok",
  "meno", "ht_now", "ntprobnp", "np125", "up", "up_any0", "ref_healthy", "time_yr", "d_all", "d_cvd", "d_cancer", "d_other", "st3")
d <- d[, keep]; rownames(d) <- NULL
dir.create("output", showWarnings = FALSE)
saveRDS(d, "output/analytic.rds")
cat("Eligible adults 1999-2004:", nrow(d), "\n")
cat("NT-proBNP subsample adults (design universe):", sum(d$in_sub), "\n")
cat("Analytic domain (CKM stage 0-2 with NT-proBNP):", sum(d$an), "\n")
print(with(d[d$an, ], table(Sex, ckm))); print(with(d[d$an, ], table(Sex, up)))
cat("Weighted adults in the subsample (millions):", round(sum(d$w_bnp[d$in_sub]) / 1e6, 1), "\n")
cat("Follow-up in analytic domain (years): median", median(d$time_yr[d$an]), " max", max(d$time_yr[d$an]), "\n")
