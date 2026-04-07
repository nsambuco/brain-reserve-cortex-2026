# =============================================================================
# Script:  03_figure1.R
# Study:   Brain reserve and cognitive trajectories — Sambuco et al., Cortex
# Purpose: Reproduce Figure 1 of the manuscript.
#
# Figure 1 shows the relationship between baseline brain volumes
# (residualized for age, sex, and total intracranial volume) and subsequent
# longitudinal cognitive change across four domains. Each scatter plot displays
# a single overall regression line with 95% CI, and individual data points
# are annotated by diagnostic group using distinct marker shapes.
#
# The six panels are:
#   Row 1: Lateral Ventricles (residualized) vs. g factor change
#           Lateral Ventricles (residualized) vs. executive function change
#   Row 2: Lateral Ventricles (residualized) vs. complex attention change
#           Hippocampus (residualized) vs. g factor change
#   Row 3: Thalamus (residualized) vs. executive function change
#           Thalamus (residualized) vs. memory change
#
# Input:
#   figure1_input.csv
#     A pre-processed file containing:
#       - diagnosis.tp2         : diagnostic group at follow-up (HC / MCI / D)
#       - g_factor_change       : change in general cognitive factor (T2 - T1)
#       - ExecFunc_change       : change in executive function composite
#       - ComplexAttention_change: change in complex attention composite
#       - Memory_change         : change in memory composite
#       - LateralVentricles_resid: standardized residuals of lateral ventricle
#                                  volume after regressing out age, sex, TIV
#       - Hippocampus_resid     : standardized residuals of hippocampal volume
#       - Thalamus_resid        : standardized residuals of thalamic volume
#
#     NOTE: Residuals were computed using internally studentized residuals
#     (equivalent to rstandard() in R), regressing each brain volume against
#     age (PTDOBYY), sex (PTGENDER), and TIV in the full sample.
#     The raw ADNI dataset is not distributed here; see README.md for access.
#
# Output:
#   figure1.png  (300 dpi, 10 x 10 inches)
#
# Authors: Nicola Sambuco et al.
# Contact: nicola.sambuco@uniba.it
# =============================================================================


# --- 0. Required packages ----------------------------------------------------
packages <- c("ggplot2", "ggpubr", "readr")
installed <- packages %in% rownames(installed.packages())
if (any(!installed)) install.packages(packages[!installed])
lapply(packages, library, character.only = TRUE)


# --- 1. Load pre-processed figure input data ---------------------------------
df <- read_csv("figure1_input.csv")

# Ensure diagnosis is an ordered factor (HC → MCI → D) for consistent legend
df$diagnosis.tp2 <- factor(df$diagnosis.tp2, levels = c("HC", "MCI", "D"))


# --- 2. Define plot specifications -------------------------------------------
# Each list element specifies one scatter plot panel:
#   brain : column name of the residualized brain volume (x-axis)
#   cog   : column name of the cognitive change score (y-axis)

regression_pairs <- list(
  list(brain = "LateralVentricles_resid", cog = "g_factor_change"),
  list(brain = "LateralVentricles_resid", cog = "ExecFunc_change"),
  list(brain = "LateralVentricles_resid", cog = "ComplexAttention_change"),
  list(brain = "Hippocampus_resid",       cog = "g_factor_change"),
  list(brain = "Thalamus_resid",          cog = "ExecFunc_change"),
  list(brain = "Thalamus_resid",          cog = "Memory_change")
)

# Human-readable axis labels
cog_labels <- c(
  "g_factor_change"          = "Change in g factor",
  "ExecFunc_change"          = "Change in Executive Function",
  "ComplexAttention_change"  = "Change in Complex Attention",
  "Memory_change"            = "Change in Memory"
)

brain_labels <- c(
  "LateralVentricles_resid" = "Lateral Ventricles (residualized)",
  "Hippocampus_resid"       = "Hippocampus (residualized)",
  "Thalamus_resid"          = "Thalamus (residualized)"
)

# Diagnostic group marker shapes and fills (as per manuscript legend):
#   HC  : filled circle  (shape 21, fill black)
#   MCI : open triangle  (shape 2,  fill NA)
#   D   : filled square  (shape 22, fill grey60)
diag_shapes <- c("HC" = 21, "MCI" = 2, "D" = 22)
diag_fills  <- c("HC" = "black", "MCI" = NA, "D" = "grey60")


# --- 3. Build each panel -----------------------------------------------------
overall_plots <- list()

for (pair in regression_pairs) {
  brain <- pair$brain
  cog   <- pair$cog

  p <- ggplot(df, aes(x = .data[[brain]], y = .data[[cog]])) +

    # Overall regression line with 95% CI across all diagnostic groups combined.
    # A single line is used because hierarchical regression analyses confirmed
    # no significant brain × diagnosis interaction (all ps > .30).
    geom_smooth(method = "lm", se = TRUE,
                color = "black", fill = "grey80", linewidth = 0.8) +

    # Data points annotated by diagnostic group
    geom_point(aes(shape = diagnosis.tp2, fill = diagnosis.tp2),
               size = 2.5, color = "black", stroke = 0.7) +

    scale_shape_manual(values = diag_shapes, name = "Diagnosis") +
    scale_fill_manual(values  = diag_fills,  name = "Diagnosis") +

    # Override legend keys to correctly show the mixed shape/fill combinations
    guides(
      shape = guide_legend(override.aes = list(
        shape = c(21, 2, 22),
        fill  = c("black", NA, "grey60")
      )),
      fill = "none"
    ) +

    xlab(brain_labels[brain]) +
    ylab(cog_labels[cog]) +

    theme_classic() +
    theme(
      legend.position  = "bottom",
      axis.title       = element_text(size = 11),
      axis.text        = element_text(size = 10),
      legend.title     = element_text(size = 10),
      legend.text      = element_text(size = 9)
    )

  overall_plots[[length(overall_plots) + 1]] <- p
}


# --- 4. Assemble and save the figure -----------------------------------------
# Panels are arranged in a 2-column, 3-row grid with a shared legend at bottom.
figure1 <- ggarrange(
  plotlist     = overall_plots,
  ncol         = 2,
  nrow         = 3,
  common.legend = TRUE,
  legend       = "bottom"
)

ggsave("figure1.png",
       plot   = figure1,
       width  = 10,
       height = 10,
       dpi    = 300)

cat("Figure 1 saved to figure1.png\n")

# =============================================================================
# End of script
# =============================================================================
