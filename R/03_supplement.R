## =====================================================================================================
## 03_supplement.R  --  (i) primary sex-interaction test; (ii) age-specific and age-standardized 10-y CIF
## =====================================================================================================
## INPUT   output/analytic.rds          OUTPUT  output/supplement_results.rds
##
## (i) FULLY SEX-INTERACTED COX MODEL (primary test of whether the HR for upstaging differs by sex)
##     A simple "up x Sex" term in one model forces age, race/ethnicity and CKM stage to have the same effect,
##     and the baseline hazard to have the same shape, in women and men. Here every covariate interacts with
##     sex and strata(Sex) gives each sex its own baseline hazard. Then exp(coef of up:fem) equals the ratio of
##     the sex-specific HRs (women / men) obtained from the separate models in 02_analysis.R, and its Wald P
##     is the P for interaction reported in the letter (0.11). Repeated with an eGFR spline added.
## (ii) AGE AND ABSOLUTE RISK
##     Upstaged women are younger than upstaged men, so part of the sex gap in absolute risk could be age.
##     a. 10-y CIF of CVD death among the upstaged within each sex x age group (<50, 50-64, >=65). Cells with
##        < 10 CVD deaths in 10 years are suppressed.
##     b. Direct age standardization: the sex-specific age-group CIFs are averaged using one common set of
##        age weights (the survey-weighted age distribution of all upstaged adults, both sexes pooled), so the
##        women-vs-men comparison is made at the same age mix. Bootstrap CIs use the same 500 Rao-Wu replicate
##        weights (same seed) as 02_analysis.R.
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run this script from the repository root (the folder containing run_all.R).")
suppressPackageStartupMessages({library(survey); library(survival); library(splines); library(dplyr)})
options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)
d <- readRDS("output/analytic.rds"); S <- d[d$in_sub, ]
S$Sex <- factor(S$Sex, c("Male", "Female")); S$race4 <- factor(S$race4); S$ckmf <- factor(S$ckm, levels = 0:2)
S$fem <- as.numeric(S$Sex == "Female")
des0 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_bnp, nest = TRUE, data = S); A <- subset(des0, an)
## ---- (i) fully sex-interacted cause-specific Cox model (design = domain A of the subsample design) ----
out <- list()
for (add in c("", " + ns(egfr, 3)")) {
  f <- as.formula(paste0("Surv(time_yr, d_cvd) ~ up + up:fem + (ns(age, 3) + race4 + ckmf", add, "):Sex + strata(Sex)"))
  m <- svycoxph(f, design = A); b <- coef(m)["up:fem"]; se <- sqrt(vcov(m)["up:fem", "up:fem"])
  out[[length(out) + 1]] <- data.frame(model = ifelse(add == "", "fully sex-interacted, stratified baseline", "+ eGFR spline"),
    ratio_hr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p_int = 2 * pnorm(-abs(b / se)),
    hr_men = exp(coef(m)["up"]), row.names = NULL) }
int_full <- bind_rows(out)
## ---- (ii) CIF by age group among the upstaged (cif_at as in 02_analysis.R, 10-year horizon) ----
cif_at <- function(t, st, w, tt = 10) { k <- w > 0; if (!any(st[k] == 1)) return(0)
  f <- survfit(Surv(t[k], factor(st[k], c(0, sort(unique(st[k][st[k] > 0]))))) ~ 1, weights = w[k])
  as.numeric(summary(f, times = tt, extend = TRUE)$pstate[, which(f$states == "1")]) }
B <- 500; set.seed(20261129); RW <- weights(as.svrepdesign(des0, type = "subbootstrap", replicates = B), "analysis")
ages <- levels(S$agegrp); an <- S$an
cell <- function(r) list(pt = cif_at(S$time_yr[r], S$st3[r], S$w_bnp[r]), bs = sapply(1:B, function(b) cif_at(S$time_yr[r], S$st3[r], RW[r, b])))
agecif <- list(); cells <- list()
for (s in c("Male", "Female")) for (a in ages) { r <- an & S$up == 1 & S$Sex == s & S$agegrp == a
  dd <- sum(S$d_cvd[r & S$time_yr <= 10]); cl <- cell(r); cells[[paste(s, a)]] <- cl
  agecif[[length(agecif) + 1]] <- data.frame(sex = s, agegrp = a, n = sum(r), cvd_deaths_10y = dd,
    cif10 = if (dd >= 10) 100 * cl$pt else NA, lo = if (dd >= 10) 100 * quantile(cl$bs, .025) else NA, hi = if (dd >= 10) 100 * quantile(cl$bs, .975) else NA,
    shown = ifelse(dd >= 10, "yes", "suppressed (<10 deaths)")) }
agecif <- bind_rows(agecif)
## ---- direct age standardization ----
## direct standardization to pooled (both sexes) weighted age distribution of the upstaged
wa <- sapply(ages, function(a) sum(S$w_bnp[an & S$up == 1 & S$agegrp == a])); wa <- wa / sum(wa)
std <- bind_rows(lapply(c("Male", "Female"), function(s) { pt <- sum(wa * sapply(ages, function(a) cells[[paste(s, a)]]$pt))
  bs <- colSums(wa * t(sapply(ages, function(a) cells[[paste(s, a)]]$bs)))
  data.frame(sex = s, cif10_agestd = 100 * pt, lo = 100 * quantile(bs, .025), hi = 100 * quantile(bs, .975), row.names = NULL) }))
bsd <- colSums(wa * t(sapply(ages, function(a) cells[[paste("Female", a)]]$bs - cells[[paste("Male", a)]]$bs)))
std_diff <- c(diff_women_minus_men = std$cif10_agestd[2] - std$cif10_agestd[1], 100 * quantile(bsd, c(.025, .975)))
upage <- data.frame(agegrp = ages, pooled_weight_share = wa)
res <- list(int_full = int_full, agecif = agecif, upage = upage, std = std, std_diff = std_diff)
saveRDS(res, "output/supplement_results.rds"); for (k in names(res)) { cat("\n====", k, "\n"); print(res[[k]]) }
