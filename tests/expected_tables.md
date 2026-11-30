# NT-proBNP-only CKM upstaging by sex: tables

NHANES 1999–2004 surplus-sera NT-proBNP subsample, adults ≥20 y in CKM stages 0–2, linked to the 2019 public-use LMF. All estimates are survey-weighted (subsample weights, SDMVPSU/SDMVSTRA). Upstaged = CKM stage 1–2 with NT-proBNP ≥125 pg/mL (no troponin/ABI). CIF CIs: Rao-Wu rescaling bootstrap (B=500). Cells with <10 deaths are suppressed.

## Table 1. Prevalence of NT-proBNP-only upstaging

| Group | Men: n (upstaged) | Men: % (95% CI) | Women: n (upstaged) | Women: % (95% CI) |
|---|---|---|---|---|
| NT-proBNP ≥125, any stage 0–2 | 4377 (423) | 5.7 (5.1–6.3) | 4575 (1038) | 20.1 (18.7–21.5) |
| Upstaged (stage 1–2 + ≥125), all ages | 4377 (402) | 5.2 (4.6–5.9) | 4575 (949) | 17.3 (16.0–18.7) |
| Upstaged, age <50 | 2707 (18) | 0.7 (0.3–1.1) | 2556 (166) | 7.4 (6.2–8.6) |
| Upstaged, age 50-64 | 991 (92) | 8.1 (6.1–10.0) | 1069 (254) | 22.6 (20.2–24.9) |
| Upstaged, age >=65 | 679 (292) | 38.2 (34.0–42.3) | 950 (529) | 56.9 (52.6–61.3) |

Population represented (US adults, 1999–2004): upstaged men 4.08 million (3.53–4.63), upstaged women 14.48 million (12.75–16.20), out of 78.1 and 83.5 million adults in stages 0–2. Prevalence ratio women/men 3.32 (SE 0.23). Mean age of upstaged: men 66.2 y, women 60.2 y.

## Table 2. Absolute risk of CVD death (cancer and other death as competing risks)

| Group | n | CVD deaths (total / ≤10 y) | Cancer / other deaths | 10-y CIF, % (95% CI) | 15-y CIF, % (95% CI) | CVD deaths per 1,000 PY (95% CI) | Person-years (unweighted) |
|---|---|---|---|---|---|---|---|
| Men, not upstaged | 3975 | 141 / 46 | 192 / 276 | 0.7 (0.4–1.0) | 1.6 (1.3–2.0) | 1.49 (1.19–1.78) | 66670 |
| Men, upstaged | 402 | 100 / 65 | 61 / 134 | 13.3 (10.1–16.5) | 18.7 (14.6–22.9) | 17.80 (13.86–21.74) | 4221 |
| Women, not upstaged | 3626 | 85 / 29 | 114 / 218 | 0.6 (0.3–0.8) | 1.1 (0.7–1.5) | 0.98 (0.70–1.26) | 62270 |
| Women, upstaged | 949 | 157 / 92 | 80 / 244 | 6.0 (4.8–7.2) | 8.8 (7.3–10.3) | 7.79 (6.38–9.20) | 12854 |

Risk differences (percentage points, bootstrap 95% CI, bootstrap P):

| Horizon | Contrast | RD (95% CI) | P |
|---|---|---|---|
| 10 y | Men: upstaged - not | 12.64 (9.53–15.91) | <0.002 |
| 10 y | Women: upstaged - not | 5.42 (4.18–6.69) | <0.002 |
| 10 y | Upstaged: women - men | -7.34 (-10.95–-3.54) | <0.002 |
| 10 y | Not upstaged: women - men | -0.12 (-0.49–0.23) | 0.532 |
| 15 y | Men: upstaged - not | 17.08 (12.84–21.32) | <0.002 |
| 15 y | Women: upstaged - not | 7.65 (6.23–9.20) | <0.002 |
| 15 y | Upstaged: women - men | -9.96 (-14.62–-5.66) | <0.002 |
| 15 y | Not upstaged: women - men | -0.54 (-1.04–-0.07) | 0.036 |

Sex difference in the upstaging RD at 10 y (women minus men): -7.22 (-10.73–-3.44) percentage points.
Upstaged people per CVD death within 10 y: men 7.5, women 16.7; per excess CVD death (1/RD): men 7.9, women 18.4.
Age-standardized 10-y CIF among upstaged (direct, to pooled upstaged age distribution <50/50–64/≥65 = 23%/30%/46%): men 12.9 (8.5–18.2), women 6.4 (5.1–7.6); difference -6.52 (-12.27–-1.63) points.

Upstaged, by age group (10-y CVD deaths; CIF shown only if ≥10 deaths):

| Sex | Age | n | CVD deaths ≤10 y | 10-y CIF, % (95% CI) |
|---|---|---|---|---|
| Male | <50 | 18 | <10 | suppressed |
| Male | 50-64 | 92 | <10 | suppressed |
| Male | >=65 | 292 | 54 | 15.8 (11.1–20.4) |
| Female | <50 | 166 | <10 | suppressed |
| Female | 50-64 | 254 | <10 | suppressed |
| Female | >=65 | 529 | 84 | 12.3 (9.9–14.8) |

## Table 3. Relative hazard of CVD death for upstaging (survey-weighted cause-specific Cox)

| Model | Men HR (95% CI) | Women HR (95% CI) | Ratio of HRs, women/men (95% CI) | P interaction |
|---|---|---|---|---|
| age, race/ethnicity, CKM stage (sex-stratified HRs; common-baseline interaction model) | 2.95 (1.87–4.64) | 1.85 (1.20–2.86) | 0.94 (0.60–1.46) | 0.78 |
| age, race/ethnicity, CKM stage, fully sex-interacted model (stratified baseline; primary interaction test) | | | 0.63 (0.36–1.11) | 0.11 |
| + eGFR (spline) (sex-stratified HRs; common-baseline interaction model) | 2.96 (1.88–4.66) | 1.82 (1.17–2.83) | 0.96 (0.62–1.48) | 0.84 |
| + eGFR (spline), fully sex-interacted model (stratified baseline; primary interaction test) | | | 0.61 (0.35–1.09) | 0.10 |
| Sensitivity: stage 0 with ≥125 also counted | 2.89 (1.87–4.46) | 1.99 (1.30–3.05) | | |
| Falsification-type outcome: cancer death | 1.13 (0.75–1.72) | 1.70 (1.11–2.60) | 1.21 (0.80–1.82) | 0.36 |

Adjustment: age (natural spline, 3 df), race/ethnicity (4 groups), CKM stage (0/1/2); eGFR model adds an eGFR natural spline (3 df).

## Table 4. Threshold comparison (descriptive)

Sex-specific cutoffs = weighted 97.5th percentile in healthy stage-0 adults (no CVD, eGFR ≥60, UACR <30; n = 634 men / 791 women before exclusions): men 137.4, women 227.4 pg/mL. ESC age-based: 125 (<50), 250 (50–74), 500 (≥75). Sex × age cutoffs (broader reference: stage ≤1, no CVD, eGFR ≥60, UACR <30): Male <50 109.5 (n=1328); Female <50 195.1 (n=1575); Male 50-64 183.5 (n=220); Female 50-64 264.4 (n=277); Male >=65 2773 (n=113); Female >=65 661.7 (n=94). The male ≥65 cutoff rests on 113 people and is unstable.

| Threshold | Sex | n upstaged | CVD deaths among upstaged | % upstaged (95% CI) | 10-y CIF among upstaged, % (95% CI) | HR (95% CI) |
|---|---|---|---|---|---|---|
| Single 125 pg/mL | Men | 402 | 100 | 5.2 (4.6–5.9) | 13.3 (10.1–16.5) | 2.95 (1.87–4.64) |
| Single 125 pg/mL | Women | 949 | 157 | 17.3 (16.0–18.7) | 6.0 (4.8–7.2) | 1.85 (1.20–2.86) |
| Sex-specific (healthy-reference 97.5th pct) | Men | 362 | 94 | 4.6 (4.0–5.2) | 14.9 (11.2–18.6) | 3.07 (1.92–4.89) |
| Sex-specific (healthy-reference 97.5th pct) | Women | 407 | 91 | 6.7 (5.9–7.5) | 10.3 (8.2–13.0) | 1.91 (1.34–2.72) |
| ESC age-based (125/250/500) | Men | 156 | 43 | 2.3 (1.9–2.8) | 15.9 (9.8–22.2) | 3.55 (2.23–5.64) |
| ESC age-based (125/250/500) | Women | 395 | 58 | 8.7 (7.8–9.6) | 5.5 (3.9–7.4) | 2.20 (1.59–3.04) |
| Sex x age (reference 97.5th pct) | Men | 89 | 19 | 2.2 (1.6–2.7) | 13.3 (5.6–20.7) | 5.13 (2.92–9.01) |
| Sex x age (reference 97.5th pct) | Women | 183 | 40 | 3.7 (3.3–4.1) | 8.7 (5.8–12.1) | 2.97 (1.96–4.50) |

Reclassification under sex-specific cutoffs versus single 125 pg/mL:

| Sex | Category | n | CVD deaths | % of stage 0–2 | % of 125-upstaged | Population, millions | 10-y CIF, % (95% CI) |
|---|---|---|---|---|---|---|---|
| Men | Never upstaged | 3975 | 141 | 94.8 | – | 73.99 | 0.7 (0.4–1.0) |
| Men | Reclassified down (125 yes, sex-specific no) | 40 | <10 | 0.6 | 11.7 | 0.48 | suppressed |
| Men | Upstaged under both | 362 | 94 | 4.6 | 88.3 | 3.60 | 14.9 (11.2–18.6) |
| Women | Never upstaged | 3626 | 85 | 82.7 | – | 69.01 | 0.6 (0.3–0.8) |
| Women | Reclassified down (125 yes, sex-specific no) | 542 | 66 | 10.6 | 61.2 | 8.87 | 3.3 (1.9–4.4) |
| Women | Upstaged under both | 407 | 91 | 6.7 | 38.8 | 5.61 | 10.3 (8.2–13.0) |

## Table 5. Women by menopausal status and current hormone therapy (HT)

| Group | n | Median age | n upstaged | % upstaged (95% CI) | CVD deaths: upstaged / not (≤10 y: upstaged / not) | 10-y CIF upstaged | 10-y CIF not upstaged | HR (95% CI) |
|---|---|---|---|---|---|---|---|---|
| Premenopausal | 1701 | 35 | 128 | 8.2 (6.8–9.5) | <10 / <10 (<10 / <10) | suppressed | suppressed | suppressed |
| Postmenopausal, no current HT | 1584 | 63 | 567 | 31.6 (28.8–34.5) | 114 / 53 (72 / 16) | 9.1 | 1.0 | 1.90 (1.24–2.92) |
| Postmenopausal, current HT | 469 | 60 | 145 | 26.8 (22.2–31.4) | 26 / 14 (11 / <10) | 4.7 | suppressed | 2.02 (0.87–4.72) |

Menopause from RHQ (women with unknown status excluded, n = 810); current HT = any current female hormone use item. CIFs are suppressed where the cell has <10 CVD deaths within 10 y. HT group: 26 CVD deaths among upstaged and 14 among not upstaged over full follow-up; estimates imprecise.
