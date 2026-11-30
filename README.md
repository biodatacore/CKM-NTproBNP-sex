# Sex-asymmetric NT-proBNP upstaging in CKM syndrome (NHANES 1999–2004): reproducible analysis

This repository has all the code and public data needed to reproduce every number, table and figure in a research letter. The letter asks what happens when one sex-neutral NT-proBNP threshold (≥125 pg/mL) is used on its own to move US adults from cardiovascular-kidney-metabolic (CKM) stage 1–2 up to stage 3.

**Main findings reproduced here** (NHANES 1999–2004, n = 8,952 adults in CKM stages 0–2, deaths through 2019):

- NT-proBNP alone upstaged 17.3% of women and 5.2% of men, a prevalence ratio of 3.3.
- The 10-year risk of cardiovascular (CVD) death after upstaging was 6.0% in women and 13.3% in men.
- The adjusted hazard ratios (HRs) for upstaging were 1.85 in women and 2.95 in men. The ratio of HRs was 0.63 (P for interaction = 0.11).
- Sex-specific cutoffs (227 pg/mL in women, 137 pg/mL in men) narrowed the gap.

---

## 1. Quick start

```bash
# from the repository root (the folder containing run_all.R)
Rscript -e 'install.packages("renv"); renv::restore()'   # optional: install the exact package versions in renv.lock
Rscript run_all.R                                         # downloads/verifies the data, then runs the whole analysis
Rscript tests/verify_results.R                            # checks every reported number: expect "ALL CHECKS PASSED"
```

Offline? Run `Rscript run_all.R bundled` to use the compressed copies of the CDC files shipped in `data/raw_bundled/`.

**Runtime:** about 1.5 minutes on a single core of a modern Linux machine (most of it is spent on 500 bootstrap replicates). Downloading the data takes about 15 seconds on a fast connection.

## 2. Software

| Component | Version used |
|---|---|
| R | 4.5.0 (2025-04-11), x86_64 Linux |
| survey | 4.4-2 |
| survival | 3.8-3 |
| dplyr | 1.1.4 |
| haven | 2.5.4 |
| ggplot2 | 3.5.1 |
| patchwork | 1.3.0 |
| ragg | 1.3.3 |
| digest | 0.6.37 |
| splines, grid, stats | base R |

- `renv.lock` records these versions and all their dependencies (58 packages), so `renv::restore()` recreates the environment.
- The bootstrap uses `set.seed(20261129)` with R's default random-number generator (Mersenne-Twister, Inversion, Rejection sampling). `run_all.R` sets this explicitly. The bootstrap confidence intervals are reproducible to the last digit with these package versions. Other `survey` versions could change the replicate weights.
- ggplot2 3.5.x prints one harmless deprecation warning about `legend.position` while drawing Figure 1.

## 3. Data sources (all public-use)

Every input file is a **public-use** file from the US National Center for Health Statistics (NCHS). No restricted-use data are used or needed.

| Data | Files (1999–2000 / 2001–02 / 2003–04) | Used for |
|---|---|---|
| Demographics | DEMO, DEMO_B, DEMO_C | age, sex, race and ethnicity, pregnancy, exam status, survey design (SDMVPSU, SDMVSTRA) |
| NT-proBNP (surplus sera) | SSBNP_A (one file, all 3 cycles) | NT-proBNP (pg/mL) and the subsample weights WTSSCB4Y/WTSSCB2Y |
| Body measures | BMX, BMX_B, BMX_C | BMI, waist |
| Blood pressure exam / questionnaire | BPX…, BPQ… | systolic/diastolic BP, BP medication |
| Cholesterol | LAB13, L13_B, L13_C | total and HDL cholesterol |
| Triglycerides (fasting subsample) | LAB13AM, L13AM_B, L13AM_C | triglycerides |
| Fasting glucose | LAB10AM, L10AM_B, L10AM_C | fasting plasma glucose |
| HbA1c | LAB10, L10_B, L10_C | glycohemoglobin |
| Biochemistry | LAB18, L40_B, L40_C | serum creatinine, which gives eGFR |
| Urine albumin/creatinine | LAB16, L16_B, L16_C | UACR |
| Diabetes, medical conditions, smoking | DIQ…, MCQ…, SMQ… | diabetes, prior CVD, smoking |
| Prescription medicines | RXQ_RX, RXQ_RX_B, RXQ_RX_C | statin use (for the PREVENT equation) |
| Reproductive health | RHQ, RHQ_B, RHQ_C | menopause, current hormone therapy |
| **Linked Mortality File, public-use, 2019** | NHANES_1999_2000 / 2001_2002 / 2003_2004 _MORT_2019_PUBLIC.dat | vital status, follow-up months, underlying cause of death (through Dec 31, 2019) |

- `data/raw_files_sha256.csv` lists all 49 files with the official download URL, size and SHA256 checksum of each.
  - NHANES files: `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/<cycle start year>/DataFiles/<FILE>.xpt`
  - Linked Mortality Files: `https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/<FILE>.dat`
- `data/raw_bundled/` holds gzip-compressed copies of the same 49 files (15 MB). They were downloaded from those URLs and are byte-identical to them: their SHA256 matches after decompression. They are shipped so the analysis still runs if a URL moves.
- `data/reference/prevent_base10_total_cvd_coefficients.csv` holds the published coefficients of the AHA PREVENT base 10-year total-CVD equation (as distributed in the CRAN package *preventr*). These are used only for the stage-3 "predicted risk ≥20%" criterion.

**Download steps.** `R/00_download_data.R` (step 0 of `run_all.R`) does the following for each file:

1. It keeps an existing verified copy in `data/raw/`.
2. Otherwise it downloads the file from the CDC/NCHS URL.
3. If the download fails, it unpacks the bundled copy instead.
4. It then checks the size and SHA256 of all 49 files and stops if any differs.

Run `Rscript R/00_download_data.R download` to force fresh downloads from CDC. That re-verifies the bundled copies against the live CDC files.

## 4. Run order

| Step | Script | What it does | Main output |
|---|---|---|---|
| 0 | `R/00_download_data.R` | gets the 49 public files and verifies their SHA256 | `data/raw/` |
| 1 | `R/01_prepare_analytic.R` | builds the person-level file: eligibility, CKM staging, NT-proBNP exposure, mortality outcomes | `output/analytic.rds` |
| 2 | `R/02_analysis.R` | prevalence, Aalen-Johansen cumulative incidence, cause-specific Cox, threshold comparison, menopause/HT strata | `output/main_results.rds` |
| 3 | `R/03_supplement.R` | fully sex-interacted Cox test (primary interaction P), age-specific and age-standardized 10-year risk | `output/supplement_results.rds` |
| 4 | `R/04_figure.R` | Figure 1 (A: % upstaged by sex and age; B: 10-year CVD-death risk) | `figures/figure1_ntprobnp_upstaging.png/.pdf` |
| 5 | `R/05_tables.R` | Tables 1–5 | `tables/tables.md` |
| check | `tests/verify_results.R` | compares regenerated results with every reported number | console + `output/verification_report.csv` |

`run_all.R` runs steps 0–5 in order and writes one log per step to `output/logs/`. Every script must be run from the repository root and uses relative paths only.

## 5. Methods in plain language

Each script opens with a detailed comment block. The essentials are below.

**Population.**
- Adults aged ≥20 years, examined in the NHANES mobile examination center, not pregnant, and eligible for mortality linkage.
- They must also be in the random surplus-serum subsample in which NT-proBNP was measured (11,636 adults).
- The analytic group (a survey "domain") is the 8,952 people with NT-proBNP, complete CKM staging, CKM stage 0–2, and known race/ethnicity and follow-up.

**CKM staging** follows the 2023 AHA presidential advisory, with the 2026 guideline's stage-3 risk threshold and KDIGO kidney categories. Each person gets the highest stage whose criteria they meet. A missing component counts as absent.

- **Stage 1:** BMI ≥25 kg/m², waist ≥88 cm (women) or ≥102 cm (men), or prediabetes (fasting glucose 100–125 mg/dL or HbA1c 5.7–6.4%).
- **Stage 2:** any of the following:
  - triglycerides ≥135 mg/dL;
  - hypertension (BP ≥130/80 mm Hg or on treatment);
  - metabolic syndrome (≥3 of 5 criteria);
  - diabetes (self-report, medication, HbA1c ≥6.5% or fasting glucose ≥126 mg/dL);
  - moderate-to-high-risk CKD by KDIGO eGFR × albuminuria.
- **Stage 3:** very-high-risk CKD, or PREVENT 10-year CVD risk ≥20%. Subclinical-disease biomarkers are *not* used here, because NT-proBNP is the exposure.
- **Stage 4:** self-reported coronary heart disease, angina, heart attack, stroke or heart failure.
- eGFR uses the CKD-EPI 2021 creatinine equation. Creatinine values from 1999–2000 are recalibrated as CDC recommends.

**Exposure.**
- **"Upstaged":** CKM stage 1 or 2 with NT-proBNP ≥125 pg/mL. Stage 0 cannot be upstaged, because the CKM framework counts subclinical CVD toward stage 3 only in people with risk factors.
- Sensitivity analysis: stage 0 with NT-proBNP ≥125 pg/mL is also counted.
- Comparison thresholds:
  - sex-specific: the survey-weighted 97.5th percentile in healthy stage-0 adults (no CVD, eGFR ≥60, UACR <30 or missing), which is 137.4 pg/mL in men and 227.4 pg/mL in women;
  - ESC age-based: 125, 250 and 500 pg/mL at <50, 50–74 and ≥75 years;
  - sex × age-specific 97.5th percentiles.

**Outcome.**
- CVD death is an underlying cause coded in the public-use LMF as 001 (heart disease) or 005 (cerebrovascular).
- Cancer (002) and all other deaths are competing events.
- Follow-up runs from the exam to death or December 31, 2019 (median 17.3 years).

**Survey design.**
- Every estimate uses the NT-proBNP subsample weight, the PSU (`SDMVPSU`) and the stratum (`SDMVSTRA`), via `svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_bnp, nest = TRUE)` with `survey.lonely.psu = "adjust"`.
- The subsample weights for 1999–2002 (4-year weight) and 2003–04 (2-year weight) are combined by the NCHS rule (× 2/3 and × 1/3) to represent 1999–2004.
- The design is built on the whole subsample, and the analytic group is selected with `subset()` (subpopulation estimation). This keeps every PSU in the variance calculation, so standard errors are not understated.

**Absolute risk.**
- The survey-weighted Aalen-Johansen cumulative incidence function (CIF) of CVD death is estimated at 10 and 15 years, with cancer and other death as competing risks.
- 95% CIs, risk differences and the number upstaged per CVD death (1/CIF) come from 500 Rao-Wu rescaling bootstrap replicates (`as.svrepdesign(type = "subbootstrap")`, seed 20261129). These resample PSUs within strata.
- Age-specific and directly age-standardized CIFs are in `R/03_supplement.R`.

**Relative risk.**
- Survey-weighted cause-specific Cox models (`svycoxph`) for CVD death are fitted on the time-since-exam scale, with other deaths censored.
- They are adjusted for age (natural spline, 3 df), race and ethnicity (4 groups) and CKM stage, and fitted separately by sex.
- The sex difference is the ratio of HRs (women/men). Its primary test comes from a fully sex-interacted model with a sex-stratified baseline hazard.
- Sensitivity analyses add an eGFR spline, use the stage-0-inclusive definition, and use cancer death as a comparison outcome.

**Disclosure control.** Cells with fewer than 10 CVD deaths are shown as "<10" or suppressed.

## 6. Verifying the results

`Rscript tests/verify_results.R` prints PASS or FAIL for each item and exits with status 1 if anything fails. It runs these checks:

1. **Letter and Figure 1 numbers (89 items).** `tests/expected_results.csv` lists every numeric result stated in the letter text and plotted in Figure 1, as printed, with the R expression that regenerates it. An item passes if the regenerated value rounds to the printed value.
2. **Table numbers (561 items).** Every number in the regenerated `tables/tables.md` is compared, in order, with the reference copy `tests/expected_tables.md`.
3. **Analytic file.** The regenerated `output/analytic.rds` must equal the shipped `data/derived/ckm_ntprobnp_analytic.csv` column by column.
4. **Figure PNG checksum.** This is informational only: byte-identical images also depend on fonts and the graphics library.

With the software versions above, all 651 checks pass.

## 7. Folder map

```
run_all.R                        runs steps 0-5 in order
renv.lock                        exact R package versions
R/00_download_data.R             download + SHA256 verification of the public raw files
R/01_prepare_analytic.R          analytic file (eligibility, CKM staging, exposure, outcomes)
R/02_analysis.R                  main estimates
R/03_supplement.R                sex-interaction test, age-specific / age-standardized risk
R/04_figure.R                    Figure 1
R/05_tables.R                    Tables 1-5
data/raw_files_sha256.csv        file list: CDC/NCHS URL, size, SHA256, description
data/raw_bundled/*.gz            compressed byte-identical copies of the 49 CDC/NCHS files
data/raw/                        (created) uncompressed raw files; not tracked by git
data/reference/                  PREVENT base-model coefficients
data/derived/                    analytic file (CSV and RDS), as produced by step 1
figures/                         Figure 1 (PNG, PDF), as produced by step 4
tables/tables.md                 Tables 1-5, as produced by step 5
tests/verify_results.R           verification script
tests/expected_results.csv       every number reported in the letter and Figure 1
tests/expected_tables.md         reference copy of Tables 1-5
tests/expected_figure1_png_sha256.txt  reference checksum of Figure 1 (informational)
output/                          (created) results .rds, logs, verification report; not tracked by git
SHA256SUMS                       checksums of every tracked file
LICENSE                          MIT license for the code
```

`SHA256SUMS` checks the integrity of the files as distributed: run `sha256sum -c SHA256SUMS` on Linux, or `shasum -a 256 -c SHA256SUMS` on macOS. After a full re-run, every regenerated file has the same checksum except `figures/figure1_ntprobnp_upstaging.pdf`. Its checksum changes because the PDF embeds its creation time.

## 8. Derived analytic file: main variables

The derived file is `data/derived/ckm_ntprobnp_analytic.csv`. It has one row per eligible adult from 1999–2004 (13,420 rows).

| Variable | Meaning |
|---|---|
| SEQN, cycle | NHANES respondent ID; first year of the 2-year cycle |
| SDMVPSU, SDMVSTRA, w_bnp | PSU, stratum, combined NT-proBNP subsample weight |
| in_sub, an | in the NT-proBNP subsample (design universe); in the analytic domain |
| age, agegrp, female, Sex, race4 | demographics |
| bmi, waist, sbp, dbp, bpmed, hba1c, fpg, tc, hdl, tg, smoke, diabetes, statin, scr, egfr, uacr, prior_cvd | risk factors |
| prevent10, kdigo_cr, adip_conv, prediab, htn130, tg135, dm_ckm, mets | CKM components |
| ckm, ckm_ok | CKM stage 0-4 without biomarkers; staging complete |
| meno, ht_now | menopause status; current hormone therapy |
| ntprobnp, np125, up, up_any0, ref_healthy | NT-proBNP (pg/mL), ≥125 flag, primary and sensitivity exposure, healthy reference flag |
| time_yr, d_all, d_cvd, d_cancer, d_other, st3 | follow-up (years), death indicators, competing-risk state (0 alive, 1 CVD, 2 cancer, 3 other) |

## 9. Notes and limitations of the data

- NT-proBNP was measured once, in sera stored for about 15 years before the assay.
- The public-use LMF gives the underlying cause of death only, so the outcome is CVD death, not incident heart failure.
- The public-use LMF perturbs some follow-up information for confidentiality. Results from the restricted-use file could differ slightly.
- The sex × age cutoff for men ≥65 years rests on 113 reference adults and is unstable.

## 10. License

The code is released under the MIT License; see `LICENSE`.

The NHANES and NCHS Linked Mortality data are US public-domain public-use files from CDC/NCHS. The PREVENT coefficients in `data/reference/` are published values (Khan et al., Circulation 2024) obtained via the preventr R package.
