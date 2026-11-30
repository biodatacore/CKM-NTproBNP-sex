## =====================================================================================================
## 05_tables.R  --  Tables 1-5 (markdown) from the saved results; no new estimation
## =====================================================================================================
## INPUT   output/main_results.rds, output/supplement_results.rds, output/analytic.rds
## OUTPUT  tables/tables.md
##   Table 1  prevalence of NT-proBNP-only upstaging (by sex, by sex x age) and population counts
##   Table 2  absolute risk: deaths, 10-/15-y CIF of CVD death, crude rates, risk differences,
##            number upstaged per CVD death, age-specific and age-standardized CIF
##   Table 3  relative hazards (cause-specific Cox) and sex-interaction tests, sensitivity and cancer outcome
##   Table 4  threshold comparison (125 vs sex-specific vs ESC age-based vs sex x age) and reclassification
##   Table 5  women by menopausal status and current hormone therapy
## Formatting: f1 = 1 decimal, f2 = 2 decimals; CIs printed as "est (lo-hi)". Cells with <10 deaths suppressed.
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run this script from the repository root (the folder containing run_all.R).")
dir.create("tables", showWarnings = FALSE)
r <- readRDS("output/main_results.rds"); s <- readRDS("output/supplement_results.rds")
f1 <- function(x) sprintf("%.1f", x); f2 <- function(x) sprintf("%.2f", x)
ci <- function(e, l, h, f = f1) paste0(f(e), " (", f(l), "\u2013", f(h), ")")
pv <- function(p) ifelse(p < .001, "<0.001", sprintf("%.2f", p))
L <- c("# NT-proBNP-only CKM upstaging by sex: tables", "",
 "NHANES 1999\u20132004 surplus-sera NT-proBNP subsample, adults \u226520 y in CKM stages 0\u20132, linked to the 2019 public-use LMF. All estimates are survey-weighted (subsample weights, SDMVPSU/SDMVSTRA). Upstaged = CKM stage 1\u20132 with NT-proBNP \u2265125 pg/mL (no troponin/ABI). CIF CIs: Rao-Wu rescaling bootstrap (B=500). Cells with <10 deaths are suppressed.", "",
 "## Table 1. Prevalence of NT-proBNP-only upstaging", "",
 "| Group | Men: n (upstaged) | Men: % (95% CI) | Women: n (upstaged) | Women: % (95% CI) |", "|---|---|---|---|---|")
P <- r$prev; ns <- r$nraw_s; na <- r$nraw
row <- function(lab, m, w, nm, nw) paste0("| ", lab, " | ", nm, " | ", ci(m$pct, m$lo, m$hi), " | ", nw, " | ", ci(w$pct, w$lo, w$hi), " |")
pp <- P[P$measure == P$measure[1], ]
L <- c(L, row("NT-proBNP \u2265125, any stage 0\u20132", pp[pp$Sex == "Male", ], pp[pp$Sex == "Female", ], paste0(ns$n[1], " (", ns$n_np125[1], ")"), paste0(ns$n[2], " (", ns$n_np125[2], ")")))
pu <- P[grepl("Upstaged", P$measure) & is.na(P$agegrp), ]
L <- c(L, row("Upstaged (stage 1\u20132 + \u2265125), all ages", pu[pu$Sex == "Male", ], pu[pu$Sex == "Female", ], paste0(ns$n[1], " (", ns$n_up[1], ")"), paste0(ns$n[2], " (", ns$n_up[2], ")")))
for (a in c("<50", "50-64", ">=65")) { q <- P[!is.na(P$agegrp) & P$agegrp == a, ]; nm <- na[na$agegrp == a & na$Sex == "Male", ]; nw <- na[na$agegrp == a & na$Sex == "Female", ]
  L <- c(L, row(paste0("Upstaged, age ", a), q[q$Sex == "Male", ], q[q$Sex == "Female", ], paste0(nm$n, " (", nm$n_up, ")"), paste0(nw$n, " (", nw$n_up, ")"))) }
pc <- r$popc; rf <- r$ratio_fw
L <- c(L, "", paste0("Population represented (US adults, 1999\u20132004): upstaged men ", f2(pc$upstaged_millions[1]), " million (", f2(pc$lo[1]), "\u2013", f2(pc$hi[1]), "), upstaged women ", f2(pc$upstaged_millions[2]), " million (", f2(pc$lo[2]), "\u2013", f2(pc$hi[2]), "), out of ", f1(pc$stage02_millions[1]), " and ", f1(pc$stage02_millions[2]), " million adults in stages 0\u20132. Prevalence ratio women/men ", f2(rf[1]), " (SE ", f2(attr(rf, "var")^.5), "). Mean age of upstaged: men ", f1(r$agemean$age[3]), " y, women ", f1(r$agemean$age[4]), " y."), "")
ab <- r$absr; rt <- r$rates
L <- c(L, "## Table 2. Absolute risk of CVD death (cancer and other death as competing risks)", "",
 "| Group | n | CVD deaths (total / \u226410 y) | Cancer / other deaths | 10-y CIF, % (95% CI) | 15-y CIF, % (95% CI) | CVD deaths per 1,000 PY (95% CI) | Person-years (unweighted) |", "|---|---|---|---|---|---|---|---|")
for (i in 1:4) L <- c(L, paste0("| ", ab$group[i], " | ", ab$n[i], " | ", ab$cvd_deaths[i], " / ", ab$cvd_deaths_10y[i], " | ", ab$cancer_deaths[i], " / ", ab$other_deaths[i], " | ",
  ci(ab$cif10[i], ab$cif10_lo[i], ab$cif10_hi[i]), " | ", ci(ab$cif15[i], ab$cif15_lo[i], ab$cif15_hi[i]), " | ", ci(rt$rate_per_1000py[i], rt$lo[i], rt$hi[i], f2), " | ", round(rt$person_years[i]), " |"))
rd <- r$rdt
L <- c(L, "", "Risk differences (percentage points, bootstrap 95% CI, bootstrap P):", "", "| Horizon | Contrast | RD (95% CI) | P |", "|---|---|---|---|")
for (i in 1:nrow(rd)) L <- c(L, paste0("| ", rd$horizon_y[i], " y | ", rd$contrast[i], " | ", ci(rd$diff_pct_points[i], rd$lo[i], rd$hi[i], f2), " | ", ifelse(rd$p_boot[i] == 0, "<0.002", sprintf("%.3f", rd$p_boot[i])), " |"))
L <- c(L, "", paste0("Sex difference in the upstaging RD at 10 y (women minus men): ", ci(r$did[1], r$did[2], r$did[3], f2), " percentage points."),
 paste0("Upstaged people per CVD death within 10 y: men ", f1(r$nnd[1, 2]), ", women ", f1(r$nnd[2, 2]), "; per excess CVD death (1/RD): men ", f1(r$nnd[1, 3]), ", women ", f1(r$nnd[2, 3]), "."),
 paste0("Age-standardized 10-y CIF among upstaged (direct, to pooled upstaged age distribution <50/50\u201364/\u226565 = ", paste(sprintf("%.0f%%", 100 * s$upage$pooled_weight_share), collapse = "/"), "): men ", ci(s$std$cif10_agestd[1], s$std$lo[1], s$std$hi[1]), ", women ", ci(s$std$cif10_agestd[2], s$std$lo[2], s$std$hi[2]), "; difference ", ci(s$std_diff[1], s$std_diff[2], s$std_diff[3], f2), " points."), "",
 "Upstaged, by age group (10-y CVD deaths; CIF shown only if \u226510 deaths):", "", "| Sex | Age | n | CVD deaths \u226410 y | 10-y CIF, % (95% CI) |", "|---|---|---|---|---|")
ac <- s$agecif; for (i in 1:nrow(ac)) L <- c(L, paste0("| ", ac$sex[i], " | ", ac$agegrp[i], " | ", ac$n[i], " | ", ifelse(ac$cvd_deaths_10y[i] < 10, "<10", ac$cvd_deaths_10y[i]), " | ", ifelse(is.na(ac$cif10[i]), "suppressed", ci(ac$cif10[i], ac$lo[i], ac$hi[i])), " |"))
re <- r$rel; fi <- s$int_full
L <- c(L, "", "## Table 3. Relative hazard of CVD death for upstaging (survey-weighted cause-specific Cox)", "", "| Model | Men HR (95% CI) | Women HR (95% CI) | Ratio of HRs, women/men (95% CI) | P interaction |", "|---|---|---|---|---|")
for (k in 0:1) { j <- 3 * k; L <- c(L, paste0("| ", re$model[j + 1], " (sex-stratified HRs; common-baseline interaction model) | ", ci(re$hr[j + 1], re$lo[j + 1], re$hi[j + 1], f2), " | ", ci(re$hr[j + 2], re$lo[j + 2], re$hi[j + 2], f2), " | ", ci(re$hr[j + 3], re$lo[j + 3], re$hi[j + 3], f2), " | ", pv(re$p[j + 3]), " |"),
  paste0("| ", re$model[j + 1], ", fully sex-interacted model (stratified baseline; primary interaction test) | | | ", ci(fi$ratio_hr[k + 1], fi$lo[k + 1], fi$hi[k + 1], f2), " | ", pv(fi$p_int[k + 1]), " |")) }
r0 <- r$rel0; rc <- r$relc
L <- c(L, paste0("| Sensitivity: stage 0 with \u2265125 also counted | ", ci(r0$hr[1], r0$lo[1], r0$hi[1], f2), " | ", ci(r0$hr[2], r0$lo[2], r0$hi[2], f2), " | | |"),
  paste0("| Falsification-type outcome: cancer death | ", ci(rc$hr[1], rc$lo[1], rc$hi[1], f2), " | ", ci(rc$hr[2], rc$lo[2], rc$hi[2], f2), " | ", ci(rc$hr[3], rc$lo[3], rc$hi[3], f2), " | ", pv(rc$p[3]), " |"),
  "", "Adjustment: age (natural spline, 3 df), race/ethnicity (4 groups), CKM stage (0/1/2); eGFR model adds an eGFR natural spline (3 df).", "")
cs <- r$cut_sex; sa <- r$cut_sa; th <- r$thr
L <- c(L, "## Table 4. Threshold comparison (descriptive)", "",
 paste0("Sex-specific cutoffs = weighted 97.5th percentile in healthy stage-0 adults (no CVD, eGFR \u226560, UACR <30; n = ", r$ref_n[1], " men / ", r$ref_n[2], " women before exclusions): men ", cs["Male"], ", women ", cs["Female"], " pg/mL. ESC age-based: 125 (<50), 250 (50\u201374), 500 (\u226575). Sex \u00d7 age cutoffs (broader reference: stage \u22641, no CVD, eGFR \u226560, UACR <30): ",
   paste(paste0(sa$Sex, " ", sa$agegrp, " ", sa$cut, " (n=", sa$n_ref, ")"), collapse = "; "), ". The male \u226565 cutoff rests on 113 people and is unstable."), "",
 "| Threshold | Sex | n upstaged | CVD deaths among upstaged | % upstaged (95% CI) | 10-y CIF among upstaged, % (95% CI) | HR (95% CI) |", "|---|---|---|---|---|---|---|")
for (i in 1:nrow(th)) L <- c(L, paste0("| ", th$threshold[i], " | ", ifelse(th$sex[i] == "Male", "Men", "Women"), " | ", th$n_up[i], " | ", th$cvd_deaths_up[i], " | ", ci(th$pct_up[i], th$u[i], th$u.1[i]), " | ", ci(th$cif10_up[i], th$cif10_lo[i], th$cif10_hi[i]), " | ", ci(th$hr[i], th$hr_lo[i], th$hr_hi[i], f2), " |"))
dn <- r$down
L <- c(L, "", "Reclassification under sex-specific cutoffs versus single 125 pg/mL:", "", "| Sex | Category | n | CVD deaths | % of stage 0\u20132 | % of 125-upstaged | Population, millions | 10-y CIF, % (95% CI) |", "|---|---|---|---|---|---|---|---|")
for (i in 1:nrow(dn)) L <- c(L, paste0("| ", ifelse(dn$sex[i] == "Male", "Men", "Women"), " | ", dn$category[i], " | ", dn$n[i], " | ", ifelse(dn$cvd_deaths[i] < 10, "<10", dn$cvd_deaths[i]), " | ", f1(dn$pct_of_stage02[i]), " | ", ifelse(is.na(dn$pct_of_125_upstaged[i]), "\u2013", f1(dn$pct_of_125_upstaged[i])), " | ", f2(dn$pop_millions[i]), " | ",
  ifelse(dn$cvd_deaths[i] < 10, "suppressed", ci(dn$cif10[i], dn$cif10_lo[i], dn$cif10_hi[i])), " |"))
mn <- r$meno
## NCHS-style suppression of CIFs whose cell has <10 CVD deaths within 10 y (counts recomputed from the analytic file)
d <- readRDS("output/analytic.rds"); a <- d[d$in_sub & d$an & d$Sex == "Female", ]
a$g <- ifelse(a$meno == "Premenopausal", "Premenopausal", ifelse(a$meno == "Postmenopausal" & !is.na(a$ht_now), ifelse(a$ht_now == 1, "Postmenopausal, current HT", "Postmenopausal, no current HT"), NA))
d10 <- function(g, u) sum(a$d_cvd[which(a$g == g & a$up == u)] == 1 & a$time_yr[which(a$g == g & a$up == u)] <= 10)
mn$d10_up <- sapply(mn$group, d10, u = 1); mn$d10_not <- sapply(mn$group, d10, u = 0)
mn$cif10_up[mn$d10_up < 10] <- NA; mn$cif10_not[mn$d10_not < 10] <- NA
L <- c(L, "", "## Table 5. Women by menopausal status and current hormone therapy (HT)", "", "| Group | n | Median age | n upstaged | % upstaged (95% CI) | CVD deaths: upstaged / not (\u226410 y: upstaged / not) | 10-y CIF upstaged | 10-y CIF not upstaged | HR (95% CI) |", "|---|---|---|---|---|---|---|---|---|")
for (i in 1:nrow(mn)) L <- c(L, paste0("| ", mn$group[i], " | ", mn$n[i], " | ", mn$median_age[i], " | ", mn$n_up[i], " | ", ci(mn$pct_up[i], mn$up[i], mn$up.1[i]), " | ", mn$cvd_deaths_up[i], " / ", mn$cvd_deaths_not[i], " (", ifelse(mn$d10_up[i] < 10, "<10", mn$d10_up[i]), " / ", ifelse(mn$d10_not[i] < 10, "<10", mn$d10_not[i]), ") | ",
  ifelse(is.na(mn$cif10_up[i]), "suppressed", f1(mn$cif10_up[i])), " | ", ifelse(is.na(mn$cif10_not[i]), "suppressed", f1(mn$cif10_not[i])), " | ", ifelse(is.na(mn$hr[i]), "suppressed", ci(mn$hr[i], mn$hr_lo[i], mn$hr_hi[i], f2)), " |"))
L <- c(L, "", "Menopause from RHQ (women with unknown status excluded, n = 810); current HT = any current female hormone use item. CIFs are suppressed where the cell has <10 CVD deaths within 10 y. HT group: 26 CVD deaths among upstaged and 14 among not upstaged over full follow-up; estimates imprecise.")
writeLines(L, "tables/tables.md"); cat(L, sep = "\n")
