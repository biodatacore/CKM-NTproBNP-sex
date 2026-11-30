## =====================================================================================================
## 04_figure.R  --  Figure 1
## =====================================================================================================
## INPUT   output/main_results.rds
## OUTPUT  figures/figure1_ntprobnp_upstaging.png (300 dpi) and .pdf
## Panel A: weighted % of adults in CKM stages 0-2 upstaged to stage 3 by NT-proBNP >= 125 pg/mL alone, by sex
##          and age group, with design-based 95% CIs (from `prev` in 02_analysis.R).
## Panel B: 10-year cumulative incidence (Aalen-Johansen, competing risks) of CVD death by sex and upstaging
##          status, with bootstrap 95% CIs (from `absr`).
## Colours: men blue, women red.
## =====================================================================================================
if (!file.exists("run_all.R")) stop("Run this script from the repository root (the folder containing run_all.R).")
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
dir.create("figures", showWarnings = FALSE)
r <- readRDS("output/main_results.rds")
pa <- r$prev[!is.na(r$prev$agegrp), ]; pa$Sex <- factor(ifelse(pa$Sex == "Male", "Men", "Women"), c("Men", "Women"))
pa$agegrp <- factor(pa$agegrp, c("<50", "50-64", ">=65"), c("<50", "50\u201364", "\u226565"))
pa <- merge(pa, transform(r$nraw, Sex = ifelse(Sex == "Male", "Men", "Women"), agegrp = factor(agegrp, c("<50", "50-64", ">=65"), c("<50", "50\u201364", "\u226565"))))
cols <- c(Men = "#3B6EA8", Women = "#C8553D")
A <- ggplot(pa, aes(agegrp, pct, fill = Sex)) + geom_col(position = position_dodge(.75), width = .7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(.75), width = .2, linewidth = .4) +
  geom_text(aes(y = hi + 2.5, label = sprintf("%.1f", pct)), position = position_dodge(.75), size = 2.9) +
  scale_fill_manual(values = cols, name = NULL) + scale_y_continuous(expand = expansion(c(0, .05)), limits = c(0, 66)) +
  labs(x = "Age, y", y = "Upstaged to CKM stage 3 by NT-proBNP alone, %", title = "A") +
  theme_classic(10) + theme(legend.position = c(.2, .88), plot.title = element_text(face = "bold"))
ab <- r$absr; ab$Sex <- factor(ifelse(grepl("^Men", ab$group), "Men", "Women"), c("Men", "Women"))
ab$Status <- factor(ifelse(grepl("not", ab$group), "Not upstaged", "Upstaged"), c("Not upstaged", "Upstaged"))
B <- ggplot(ab, aes(Status, cif10, fill = Sex)) + geom_col(position = position_dodge(.75), width = .7) +
  geom_errorbar(aes(ymin = cif10_lo, ymax = cif10_hi), position = position_dodge(.75), width = .2, linewidth = .4) +
  geom_text(aes(y = cif10_hi + 0.8, label = sprintf("%.1f", cif10)), position = position_dodge(.75), size = 2.9) +
  scale_fill_manual(values = cols, guide = "none") + scale_y_continuous(expand = expansion(c(0, .05)), limits = c(0, 18.5)) +
  labs(x = "CKM stage 1\u20132, NT-proBNP \u2265125 pg/mL", y = "10-year cumulative incidence of CVD death, %", title = "B") +
  theme_classic(10) + theme(plot.title = element_text(face = "bold"))
p <- A + B + plot_layout(widths = c(1.25, 1))
ggsave("figures/figure1_ntprobnp_upstaging.png", p, width = 7.5, height = 3.6, dpi = 300, device = agg_png)
ggsave("figures/figure1_ntprobnp_upstaging.pdf", p, width = 7.5, height = 3.6, device = cairo_pdf)
