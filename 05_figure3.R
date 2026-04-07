# =============================================================================
# Script:  05_figure3.R
# Study:   Brain reserve and cognitive trajectories — Sambuco et al., Cortex
# Purpose: Reproduce Figure 3 of the manuscript.
#
# Figure 3 is a 3-panel figure comparing g-factor scores between MCI
# Non-Converters (group 0) and MCI Converters (group 1):
#
#   Panel A: Boxplot of g-factor at Timepoint 1 (baseline)
#            — illustrates a pre-existing performance gap at baseline
#   Panel B: Boxplot of g-factor at Timepoint 2 (follow-up)
#            — shows the widened gap at follow-up
#   Panel C: Estimated marginal means of g-factor at Timepoint 2,
#            adjusted for baseline g-factor, age, sex, and TIV
#            — confirms greater cognitive decline in converters
#              after controlling for baseline performance
#
# Input:
#   figure3_input.csv  (place in the same directory as this script)
#     Columns:
#       - participant_id  : anonymous participant number (MCI subsample, N = 41)
#       - MCI_conversion  : 0 = Non-Converter, 1 = Converter
#       - g_factor_tp1    : g-factor composite score at baseline
#       - g_factor_tp2    : g-factor composite score at follow-up
#       - PTDOBYY         : birth year (used as age proxy in ANCOVA)
#       - PTGENDER        : sex (F / M)
#       - TIV             : total intracranial volume (cm³)
#
#     NOTE: g-factor scores are CFA-derived composites from min-max normalized
#     neuropsychological subtests. PTDOBYY, PTGENDER, and TIV are included
#     solely to refit the ANCOVA model for Panel C. The raw ADNI dataset
#     is not distributed here; see README.md for access.
#
# Output:
#   figure3.png  (300 dpi, 15 x 5 inches)
#
# Authors: Nicola Sambuco et al.
# Contact: nicola.sambuco@uniba.it
# =============================================================================


# --- 0. Required packages ----------------------------------------------------
packages <- c("ggplot2", "ggpubr", "car", "emmeans", "readr")
installed <- packages %in% rownames(installed.packages())
if (any(!installed)) install.packages(packages[!installed])
invisible(lapply(packages, library, character.only = TRUE))


# --- 1. Load pre-processed figure input data ---------------------------------
df <- read_csv("figure3_input.csv", show_col_types = FALSE)

# MCI_conversion must be a factor so ggplot and emmeans treat it as categorical
# 0 = Non-Converter, 1 = Converter
df$MCI_conversion <- factor(df$MCI_conversion, levels = c(0, 1))
df$PTGENDER       <- as.factor(df$PTGENDER)


# --- 2. Fit ANCOVA model for Panel C -----------------------------------------
# Panel C shows estimated marginal means of g-factor at Timepoint 2,
# controlling for baseline g-factor (tp1), age, sex, and TIV.
# This isolates the conversion group effect on cognitive change over time,
# above and beyond the pre-existing baseline difference shown in Panel A.
g_factor_model_tp2_controlled <- lm(
  g_factor_tp2 ~ MCI_conversion + g_factor_tp1 + PTDOBYY + PTGENDER + TIV,
  data = df
)


# --- 3. Build the three panels -----------------------------------------------

# Shared y-axis limits for Panels A and B (raw g-factor range)
y_limits <- c(-0.3, 0.3)

# --- Panel A: g-factor at Timepoint 1 (baseline) ----------------------------
p1 <- ggplot(df, aes(x = MCI_conversion, y = g_factor_tp1)) +
  geom_boxplot(aes(fill = MCI_conversion),
               alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.5) +
  # Significance bracket: *** denotes p < .001 in the manuscript
  stat_compare_means(
    comparisons = list(c("0", "1")),
    label       = "p.signif",
    method      = "t.test",
    hide.ns     = TRUE
  ) +
  scale_fill_manual(values = c("gray80", "gray80")) +
  ggtitle("A) g-factor at Timepoint 1") +
  ylab("g-factor Score") +
  xlab("MCI Conversion Group") +
  coord_cartesian(ylim = y_limits) +
  theme_classic() +
  theme(legend.position = "none")


# --- Panel B: g-factor at Timepoint 2 (follow-up) ---------------------------
p2 <- ggplot(df, aes(x = MCI_conversion, y = g_factor_tp2)) +
  geom_boxplot(aes(fill = MCI_conversion),
               alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.5) +
  stat_compare_means(
    comparisons = list(c("0", "1")),
    label       = "p.signif",
    method      = "t.test",
    hide.ns     = TRUE
  ) +
  scale_fill_manual(values = c("gray80", "gray80")) +
  ggtitle("B) g-factor at Timepoint 2") +
  ylab("g-factor Score") +
  xlab("MCI Conversion Group") +
  coord_cartesian(ylim = y_limits) +
  theme_classic() +
  theme(legend.position = "none")


# --- Panel C: Adjusted estimated marginal means at Timepoint 2 ---------------
# emmip() extracts the estimated marginal means from the ANCOVA model and
# plots them with 95% confidence intervals.
# The y-axis here reflects model-adjusted means, not raw scores.
p3 <- emmip(g_factor_model_tp2_controlled, ~ MCI_conversion, CIs = TRUE) +
  ggtitle("C) Adjusted Means for g-factor at tp2") +
  ylab("Estimated Marginal Mean") +
  xlab("MCI Conversion Group") +
  theme_classic()


# --- 4. Assemble and save the figure -----------------------------------------
g_factor_figure <- ggarrange(p1, p2, p3, ncol = 3, nrow = 1)

ggsave(
  "figure3.png",
  plot   = g_factor_figure,
  width  = 15,
  height = 5,
  dpi    = 300
)

message("Figure 3 saved to figure3.png")

# =============================================================================
# End of script
# =============================================================================
