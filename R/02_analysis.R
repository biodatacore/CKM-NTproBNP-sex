## =====================================================================================================
## 02_analysis.R  --  Main estimates: prevalence, absolute risk, relative risk, threshold comparison, menopause/HT
## =====================================================================================================
## INPUT   output/analytic.rds   (from R/01_prepare_analytic.R)
## OUTPUT  output/main_results.rds  -- a named list; each element is described where it is created below
##
## KEY CONCEPTS FOR A NEW ANALYST
## * Survey design. NHANES is not a simple random sample: people are sampled in clusters (primary sampling
##   units, PSUs = SDMVPSU) within strata (SDMVSTRA), and some groups are over-sampled. To get estimates that
##   describe the US population, and standard errors that are honest about the clustered sampling, every analysis
##   uses (i) the sampling weight and (ii) the PSU and stratum. NT-proBNP was measured only in a random
##   subsample of stored sera, so the correct weight is the surplus-sera subsample weight (w_bnp, built in 01),
##   not the full exam weight. "nest = TRUE" tells R that PSU numbers repeat across strata.
##   options(survey.lonely.psu = "adjust") handles strata that end up with a single PSU.
## * Subpopulation (domain) estimation. We never delete people from the design. The design object is built on
##   everyone in the NT-proBNP subsample (des0), and the analytic group (CKM stage 0-2 with NT-proBNP, flag `an`)
##   is selected with subset(des0, an). This keeps all PSUs/strata in the variance calculation, which is the
##   method NCHS recommends; deleting rows first can understate standard errors.
## * Absolute risk with competing risks (Aalen-Johansen). The outcome is CVD death. People who die of cancer or
##   of other causes can no longer die of CVD, so treating them as "censored" (as a Kaplan-Meier 1 - S(t) would)
##   overstates CVD risk. The Aalen-Johansen estimator treats CVD death (state 1), cancer death (2) and other
##   death (3) as competing end states and gives the cumulative incidence function (CIF) of CVD death: the
##   probability of having died of CVD by time t. survfit() with a factor event (0 = censored, 1/2/3 = event
##   types) computes it; `weights =` makes it survey-weighted. We report the CIF at 10 and 15 years.
##   Follow-up starts at the NHANES exam and ends at death or 31 Dec 2019 (administrative censoring).
## * Bootstrap CIs for CIFs. The survey package has no closed-form variance for a weighted Aalen-Johansen CIF, so
##   CIs come from B = 500 Rao-Wu rescaling bootstrap replicate weights (as.svrepdesign(type = "subbootstrap")),
##   which resample PSUs within strata and so respect the design. Seed 20261129 makes the replicates (and hence
##   all bootstrap CIs) exactly reproducible. CI = 2.5th and 97.5th percentiles of the replicate estimates.
## * Relative risk (cause-specific Cox). svycoxph() fits a survey-weighted Cox proportional-hazards model for
##   CVD death, with design-based (linearization) standard errors. Time scale = years since the exam. Deaths
##   from cancer or other causes are censored at the time of death: this is the "cause-specific" hazard, the
##   appropriate relative measure under competing risks. Adjustment: age (natural spline, 3 df), race and
##   ethnicity (4 groups) and CKM stage (0, 1, 2). Models are fitted separately in men and women
##   (sex-specific HRs). The sex difference is a ratio of HRs (women / men) from an up x Sex interaction; the
##   primary version of that test, in which every covariate also interacts with sex, is in 03_supplement.R.
## * NT-proBNP thresholds. Primary: one sex-neutral threshold, 125 pg/mL (CKM advisory). Comparisons:
##   (a) sex-specific cutoffs = survey-weighted 97.5th percentile of NT-proBNP in healthy stage-0 adults;
##   (b) European Society of Cardiology (ESC) age-based rule-out cutoffs: 125 (<50 y), 250 (50-74 y), 500 (>=75 y);
##   (c) sex x age cutoffs = weighted 97.5th percentile within sex x age group in a broader reference group.
## * Disclosure control. Cells with < 10 CVD deaths are reported as "<10" or suppressed (NCHS practice).
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run this script from the repository root (the folder containing run_all.R).")
suppressPackageStartupMessages({library(survey); library(survival); library(splines); library(dplyr)})
options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)
d <- readRDS("output/analytic.rds")
## design universe = all adults in the NT-proBNP subsample; analytic people are flagged by `an`
S <- d[d$in_sub, ]                                         # design universe: all adults in the NT-proBNP subsample
S$Sex <- factor(S$Sex, c("Male", "Female")); S$race4 <- factor(S$race4); S$ckmf <- factor(S$ckm, levels = 0:2)   # stage 3-4 are outside the analytic domain (NA there)
## survey design on the whole subsample (weights w_bnp, PSU, strata); A = analytic domain (stage 0-2 with NT-proBNP)
des0 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_bnp, nest = TRUE, data = S)
A <- subset(des0, an)
## weighted quantile: smallest value whose cumulative weight share reaches p (used for 97.5th-percentile cutoffs)
wq <- function(x, w, p) { o <- order(x); x <- x[o]; w <- w[o]; cw <- cumsum(w) / sum(w); x[which(cw >= p)[1]] }
## Rao-Wu rescaling bootstrap: B = 500 replicate weight columns for the whole design universe (rows of S)
B <- 500; set.seed(20261129)
RW <- weights(as.svrepdesign(des0, type = "subbootstrap", replicates = B), "analysis")   # Rao-Wu rescaling bootstrap (design-consistent)
an <- S$an
## ---------- 1. prevalence ----------
## Weighted % with NT-proBNP >= 125 and % upstaged, by sex and by sex x age group, with design-based 95% CIs.
## svyby(..., svymean) on the domain A; confint() gives Wald CIs from linearization SEs.
pfun <- function(var, by) { f <- svyby(as.formula(paste0("~", var)), as.formula(paste0("~", by)), A, svymean, na.rm = TRUE)
  ci <- confint(f); data.frame(f[, 1:(ncol(f) - 2), drop = FALSE], pct = 100 * f[[var]], lo = 100 * ci[, 1], hi = 100 * ci[, 2], row.names = NULL) }
prev <- bind_rows(
  cbind(measure = "NT-proBNP >=125 (any stage 0-2)", pfun("np125", "Sex")),
  cbind(measure = "Upstaged to stage 3 (stage 1-2 with NT-proBNP >=125)", pfun("up", "Sex")),
  cbind(measure = "Upstaged to stage 3 (stage 1-2 with NT-proBNP >=125)", pfun("up", "Sex+agegrp")))
## unweighted counts (n and number upstaged) for the tables
nraw <- S[an, ] %>% group_by(Sex, agegrp) %>% summarise(n = n(), n_up = sum(up), .groups = "drop")
nraw_s <- S[an, ] %>% group_by(Sex) %>% summarise(n = n(), n_up = sum(up), n_np125 = sum(np125))
## weighted population counts (millions of US adults) upstaged, and in stages 0-2, by sex
tot <- svyby(~up, ~Sex, A, svytotal); tci <- confint(tot)
popc <- data.frame(Sex = tot$Sex, upstaged_millions = tot$up / 1e6, lo = tci[, 1] / 1e6, hi = tci[, 2] / 1e6,
  stage02_millions = svyby(~I(an * 1), ~Sex, des0, svytotal)[, 2] / 1e6)
## prevalence ratio women / men with a design-based SE (delta method via svycontrast)
ratio_fw <- svycontrast(svyby(~up, ~Sex, A, svymean, covmat = TRUE), quote(Female / Male))   # prevalence ratio women/men
## weighted mean age by sex x upstaging status
agemean <- svyby(~age, ~Sex + up, A, svymean)
## ---------- 2. absolute risk ----------
## cif_at(): weighted Aalen-Johansen CIF of CVD death (state "1") at times tt, with cancer (2) and other death (3)
## as competing events and 0 = alive/censored. Rows with zero weight (outside a bootstrap replicate) are dropped.
cif_at <- function(t, st, w, tt) { k <- w > 0; if (sum(st[k] == 1) == 0) return(rep(0, length(tt)))
  f <- survfit(Surv(t[k], factor(st[k], 0:3)) ~ 1, weights = w[k]); s <- summary(f, times = tt, extend = TRUE)
  as.numeric(s$pstate[, which(f$states == "1")]) }
## the four comparison groups: sex x upstaged (within the analytic domain)
grp <- list(`Men, not upstaged` = an & S$Sex == "Male" & S$up == 0, `Men, upstaged` = an & S$Sex == "Male" & S$up == 1,
            `Women, not upstaged` = an & S$Sex == "Female" & S$up == 0, `Women, upstaged` = an & S$Sex == "Female" & S$up == 1)
TT <- c(10, 15)
## point estimates (full-sample weights) and bootstrap replicates (one CIF per replicate weight column)
cif_pt <- sapply(grp, function(r) cif_at(S$time_yr[r], S$st3[r], S$w_bnp[r], TT))
cif_bs <- lapply(grp, function(r) t(sapply(1:B, function(b) cif_at(S$time_yr[r], S$st3[r], RW[r, b], TT))))   # B x 2
ci <- function(v) quantile(v, c(.025, .975), na.rm = TRUE)
## absr: per group n, deaths by cause, 10- and 15-y CIF (%) with bootstrap 95% CI
absr <- bind_rows(lapply(names(grp), function(g) { r <- grp[[g]]
  data.frame(group = g, n = sum(r), cvd_deaths = sum(S$d_cvd[r]), cvd_deaths_10y = sum(S$d_cvd[r] & S$time_yr[r] <= 10), cancer_deaths = sum(S$d_cancer[r]), other_deaths = sum(S$d_other[r]),
    cif10 = 100 * cif_pt[1, g], cif10_lo = 100 * ci(cif_bs[[g]][, 1])[1], cif10_hi = 100 * ci(cif_bs[[g]][, 1])[2],
    cif15 = 100 * cif_pt[2, g], cif15_lo = 100 * ci(cif_bs[[g]][, 2])[1], cif15_hi = 100 * ci(cif_bs[[g]][, 2])[2]) }))
## risk differences (upstaged - not), sex contrast of RDs, and women-vs-men risk among upstaged
## risk differences in percentage points (bootstrap CI; two-sided bootstrap P = 2 x smaller tail share)
rd <- function(a, b, j) { pt <- 100 * (cif_pt[j, a] - cif_pt[j, b]); bs <- 100 * (cif_bs[[a]][, j] - cif_bs[[b]][, j]); c(pt, ci(bs), 2 * min(mean(bs <= 0), mean(bs >= 0))) }
rdt <- bind_rows(lapply(1:2, function(j) data.frame(horizon_y = TT[j], contrast = c("Men: upstaged - not", "Women: upstaged - not", "Upstaged: women - men", "Not upstaged: women - men"),
  rbind(rd("Men, upstaged", "Men, not upstaged", j), rd("Women, upstaged", "Women, not upstaged", j), rd("Women, upstaged", "Men, upstaged", j), rd("Women, not upstaged", "Men, not upstaged", j)))))
names(rdt)[3:6] <- c("diff_pct_points", "lo", "hi", "p_boot")
## sex contrast in RD (difference-in-differences) at 10 y
did_bs <- 100 * ((cif_bs$`Women, upstaged`[, 1] - cif_bs$`Women, not upstaged`[, 1]) - (cif_bs$`Men, upstaged`[, 1] - cif_bs$`Men, not upstaged`[, 1]))
did <- c(est = 100 * ((cif_pt[1, 4] - cif_pt[1, 3]) - (cif_pt[1, 2] - cif_pt[1, 1])), ci(did_bs))
## number upstaged per CVD death within 10 y (1/CIF) and per excess CVD death (1/RD)
## nnd: upstaged people per CVD death within 10 y (100 / CIF%) and per excess CVD death (100 / RD%)
nnd <- data.frame(sex = c("Men", "Women"), upstaged_per_cvd_death_10y = 100 / absr$cif10[c(2, 4)],
  upstaged_per_excess_cvd_death_10y = 100 / rdt$diff_pct_points[rdt$horizon_y == 10][1:2])
## crude rates per 1,000 person-years (design-based ratio)
## rates: crude CVD death rate per 1,000 person-years (design-based ratio estimator svyratio)
rates <- bind_rows(lapply(names(grp), function(g) { sub <- subset(des0, grp[[g]]); r <- svyratio(~d_cvd, ~time_yr, sub); cc <- confint(r)
  data.frame(group = g, rate_per_1000py = 1000 * coef(r), lo = 1000 * cc[1], hi = 1000 * cc[2], person_years = sum(S$time_yr[grp[[g]]])) }))
## ---------- 3. relative risk ----------
## cx(): fit svycoxph, return HR, Wald 95% CI and P for one coefficient. Breslow-type survey Cox with
## design-based variance. Event = CVD death; other deaths censored (cause-specific hazard).
cx <- function(f, des, term) { m <- svycoxph(f, design = des); b <- unname(coef(m)[term]); se <- unname(sqrt(diag(vcov(m)))[term])
  c(hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se))) }
fm <- "Surv(time_yr, d_cvd) ~ up + ns(age, 3) + race4 + ckmf"
## rel: sex-specific HRs for upstaging (separate models in men and in women) and the ratio of HRs from a
## common-baseline up x Sex interaction model; base model and + eGFR spline (3 df)
rel <- bind_rows(lapply(c(base = "", eGFR = " + ns(egfr, 3)"), function(add) { f <- as.formula(paste0(fm, add))
  fi <- as.formula(paste0("Surv(time_yr, d_cvd) ~ up * Sex + ns(age, 3) + race4 + ckmf", add))
  rbind(data.frame(model = ifelse(add == "", "age, race/ethnicity, CKM stage", "+ eGFR (spline)"), sex = "Men", t(cx(f, subset(A, Sex == "Male"), "up"))),
        data.frame(model = ifelse(add == "", "age, race/ethnicity, CKM stage", "+ eGFR (spline)"), sex = "Women", t(cx(f, subset(A, Sex == "Female"), "up"))),
        data.frame(model = ifelse(add == "", "age, race/ethnicity, CKM stage", "+ eGFR (spline)"), sex = "Ratio of HRs (women/men)", t(cx(fi, A, "up:SexFemale")))) }))
## sensitivity: earlier pipeline definition (stage 0 also counted as upstaged)
## rel0: sensitivity analysis with stage 0 + NT-proBNP >= 125 also counted as exposed
rel0 <- bind_rows(data.frame(model = "stage 0 also counted", sex = "Men", t(cx(update(as.formula(fm), . ~ . - up + up_any0), subset(A, Sex == "Male"), "up_any0"))),
  data.frame(model = "stage 0 also counted", sex = "Women", t(cx(update(as.formula(fm), . ~ . - up + up_any0), subset(A, Sex == "Female"), "up_any0"))))
## secondary: cancer death (cause-specific)
## relc: same model with cancer death as the outcome (non-CVD comparison outcome)
relc <- bind_rows(lapply(c("Male", "Female"), function(s) data.frame(outcome = "Cancer death", sex = s, t(cx(Surv(time_yr, d_cancer) ~ up + ns(age, 3) + race4 + ckmf, subset(A, Sex == s), "up")))),
  data.frame(outcome = "Cancer death", sex = "Ratio of HRs (women/men)", t(cx(Surv(time_yr, d_cancer) ~ up * Sex + ns(age, 3) + race4 + ckmf, A, "up:SexFemale"))))
## ---------- 4. threshold comparison ----------
## ref1 = healthy stage-0 reference (stage 0, no prior CVD, eGFR >= 60, UACR < 30 or missing)
## ref2 = broader reference for sex x age cells (stage 0-1, same health criteria), because few stage-0 adults are >= 65
ref1 <- S$ref_healthy                                                     # stage 0, no CVD, eGFR>=60, UACR<30 (or missing)
ref2 <- S$an & S$ckm <= 1 & S$prior_cvd %in% 0 & S$egfr >= 60 & (is.na(S$uacr) | S$uacr < 30)   # broader reference for sex x age cells
## cut_sex: sex-specific cutoffs (weighted 97.5th percentile in ref1). Reported: men 137.4, women 227.4 pg/mL
cut_sex <- sapply(c("Male", "Female"), function(s) { r <- ref1 & S$Sex == s; wq(S$ntprobnp[r], S$w_bnp[r], .975) })
cut_sa <- expand.grid(Sex = c("Male", "Female"), agegrp = levels(S$agegrp), stringsAsFactors = FALSE)
cut_sa$cut <- mapply(function(s, a) { r <- ref2 & S$Sex == s & S$agegrp == a; wq(S$ntprobnp[r], S$w_bnp[r], .975) }, cut_sa$Sex, cut_sa$agegrp)
cut_sa$n_ref <- mapply(function(s, a) sum(ref2 & S$Sex == s & S$agegrp == a), cut_sa$Sex, cut_sa$agegrp)
ref_n <- c(stage0_ref_men = sum(ref1 & S$Sex == "Male"), stage0_ref_women = sum(ref1 & S$Sex == "Female"))
## ESC age-based cutoffs
esc <- ifelse(S$age < 50, 125, ifelse(S$age < 75, 250, 500))
cutv <- list(`Single 125 pg/mL` = rep(125, nrow(S)), `Sex-specific (healthy-reference 97.5th pct)` = cut_sex[as.character(S$Sex)],
  `ESC age-based (125/250/500)` = esc, `Sex x age (reference 97.5th pct)` = cut_sa$cut[match(paste(S$Sex, S$agegrp), paste(cut_sa$Sex, cut_sa$agegrp))])
## thr: for each threshold rule and sex -- n upstaged, CVD deaths, weighted % upstaged (Wald CI),
## 10-y CIF among the upstaged (bootstrap CI) and adjusted HR. The design is rebuilt so the new exposure `u` is in it.
thr <- bind_rows(lapply(names(cutv), function(k) { u <- as.integer(S$ckm %in% 1:2 & S$ntprobnp >= cutv[[k]]); S$u <- u; des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_bnp, nest = TRUE, data = S)
  Ak <- subset(des, an); bind_rows(lapply(c("Male", "Female"), function(s) { r <- an & S$Sex == s; ru <- r & u == 1
    pc <- svymean(~u, subset(Ak, Sex == s)); h <- cx(Surv(time_yr, d_cvd) ~ u + ns(age, 3) + race4 + ckmf, subset(Ak, Sex == s), "u")
    bs <- sapply(1:B, function(b) cif_at(S$time_yr[ru], S$st3[ru], RW[ru, b], 10))
    data.frame(threshold = k, sex = s, n_up = sum(ru), cvd_deaths_up = sum(S$d_cvd[ru]), pct_up = 100 * coef(pc), pct_lo = 100 * (coef(pc) - 1.96 * SE(pc)), pct_hi = 100 * (coef(pc) + 1.96 * SE(pc)),
      cif10_up = 100 * cif_at(S$time_yr[ru], S$st3[ru], S$w_bnp[ru], 10), cif10_lo = 100 * ci(bs)[1], cif10_hi = 100 * ci(bs)[2], hr = h["hr"], hr_lo = h["lo"], hr_hi = h["hi"]) })) }))
## reclassified down: upstaged at 125 but not at the sex-specific cutoff
## down: women/men upstaged at 125 but not at the sex-specific cutoff ("reclassified down"), compared with those
## never upstaged and those upstaged under both rules (weighted shares, population counts, 10-y CIF)
u125 <- S$ckm %in% 1:2 & S$ntprobnp >= 125; usx <- S$ckm %in% 1:2 & S$ntprobnp >= cutv[[2]]
down <- bind_rows(lapply(c("Male", "Female"), function(s) { r <- an & S$Sex == s; w <- S$w_bnp
  cats <- list(`Never upstaged` = r & !u125, `Reclassified down (125 yes, sex-specific no)` = r & u125 & !usx, `Upstaged under both` = r & u125 & usx)
  bind_rows(lapply(names(cats), function(cn) { rr <- cats[[cn]]; bs <- if (sum(rr) > 0) sapply(1:B, function(b) cif_at(S$time_yr[rr], S$st3[rr], RW[rr, b], 10)) else NA
    data.frame(sex = s, category = cn, n = sum(rr), cvd_deaths = sum(S$d_cvd[rr]), pct_of_stage02 = 100 * sum(w[rr]) / sum(w[r]),
      pct_of_125_upstaged = ifelse(cn == "Never upstaged", NA, 100 * sum(w[rr]) / sum(w[r & u125])), pop_millions = sum(w[rr]) / 1e6,
      cif10 = 100 * cif_at(S$time_yr[rr], S$st3[rr], w[rr], 10), cif10_lo = 100 * ci(bs)[1], cif10_hi = 100 * ci(bs)[2]) })) }))
## ---------- 5. women: menopause and current hormone therapy ----------
## Strata: premenopausal; postmenopausal without current HT; postmenopausal with current HT.
## Women with unknown menopause status, or postmenopausal with missing HT, are left out of these strata.
## CIF and HR are computed only when the cell has >= 10 CVD deaths.
S$mgrp <- with(S, ifelse(female == 1 & meno == "Premenopausal", "Premenopausal", ifelse(female == 1 & meno == "Postmenopausal" & ht_now %in% 0, "Postmenopausal, no current HT",
  ifelse(female == 1 & meno == "Postmenopausal" & ht_now %in% 1, "Postmenopausal, current HT", NA))))
des0m <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_bnp, nest = TRUE, data = S)
meno <- bind_rows(lapply(c("Premenopausal", "Postmenopausal, no current HT", "Postmenopausal, current HT"), function(g) { r <- an & S$mgrp %in% g
  dm <- subset(des0m, an & mgrp %in% g); pc <- svymean(~up, dm); np <- svymean(~np125, dm)
  e_up <- sum(S$d_cvd[r & S$up == 1]); e_no <- sum(S$d_cvd[r & S$up == 0])
  c10 <- function(rr) if (sum(S$d_cvd[rr]) >= 10) 100 * cif_at(S$time_yr[rr], S$st3[rr], S$w_bnp[rr], 10) else NA
  h <- if (min(e_up, e_no) >= 10) cx(Surv(time_yr, d_cvd) ~ up + ns(age, 3) + race4 + ckmf, dm, "up") else c(hr = NA, lo = NA, hi = NA, p = NA)
  data.frame(group = g, n = sum(r), median_age = median(S$age[r]), n_up = sum(r & S$up == 1), pct_np125 = 100 * coef(np), pct_up = 100 * coef(pc), pct_up_lo = 100 * (coef(pc) - 1.96 * SE(pc)), pct_up_hi = 100 * (coef(pc) + 1.96 * SE(pc)),
    cvd_deaths_up = ifelse(e_up < 10, "<10", as.character(e_up)), cvd_deaths_not = ifelse(e_no < 10, "<10", as.character(e_no)),
    cif10_up = c10(r & S$up == 1), cif10_not = c10(r & S$up == 0), hr = h["hr"], hr_lo = h["lo"], hr_hi = h["hi"]) }))
## ---------- save ----------
## cif_curve: weighted CIF curves (every 0.25 y to 18 y) by group, kept for plotting
res <- list(prev = prev, nraw = nraw, nraw_s = nraw_s, popc = popc, ratio_fw = ratio_fw, agemean = agemean, absr = absr, rdt = rdt, did = did, nnd = nnd, rates = rates,
  rel = rel, rel0 = rel0, relc = relc, cut_sex = cut_sex, cut_sa = cut_sa, ref_n = ref_n, thr = thr, down = down, meno = meno,
  cif_curve = lapply(grp, function(r) { f <- survfit(Surv(S$time_yr[r], factor(S$st3[r], 0:3)) ~ 1, weights = S$w_bnp[r]); s <- summary(f, times = seq(0, 18, .25), extend = TRUE)
    data.frame(t = s$time, cif = 100 * s$pstate[, which(f$states == "1")]) }))
saveRDS(res, "output/main_results.rds")
for (nm in setdiff(names(res), "cif_curve")) { cat("\n====", nm, "\n"); print(res[[nm]]) }
