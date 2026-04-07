# =============================================================================
# Script:  04_figure2.R
# Study:   Brain reserve and cognitive trajectories — Sambuco et al., Cortex
# Purpose: Reproduce Figure 2 of the manuscript.
#
# Figure 2 shows the relationship between baseline thalamic subregion volumes
# (residualized for age, sex, visit interval, and TIV) and longitudinal
# cognitive change. Three panels are arranged in a single row:
#   a) Anterior Thalamus (adjusted) vs. Memory change
#   b) Medial Thalamus (adjusted)   vs. Memory change
#   c) Anterior Thalamus (adjusted) vs. Executive Function change
#
# Input:
#   figure2_input.csv  (place in the same directory as this script)
#     A pre-processed file containing:
#       - participant_id        : anonymous participant number
#       - diagnosis.tp2         : diagnostic group at follow-up (HC / MCI / D)
#       - Memory_change         : change in memory composite (T2 - T1)
#       - ExecFunc_change       : change in executive function composite (T2 - T1)
#       - Anterior_tp1_resid    : ordinary OLS residuals of baseline anterior
#                                 thalamic volume after regressing out age
#                                 (PTDOBYY), visit interval, sex (PTGENDER),
#                                 and TIV
#       - Medial_tp1_resid      : ordinary OLS residuals of baseline medial
#                                 thalamic volume (same covariates)
#
#     NOTE: Residuals are ordinary (unstandardized), equivalent to residuals()
#     in R. The raw ADNI dataset is not distributed here; see README.md.
#
# Output:
#   figure2.png  (300 dpi, 12 x 5 inches)
#
# Authors: Nicola Sambuco et al.
# Contact: nicola.sambuco@uniba.it
# =============================================================================


# --- 0. Required packages ----------------------------------------------------
packages <- c("ggplot2", "ggpubr", "readr", "patchwork")
installed <- packages %in% rownames(installed.packages())
if (any(!installed)) install.packages(packages[!installed])
invisible(lapply(packages, library, character.only = TRUE))


# --- 1. Load pre-processed figure input data ---------------------------------
df <- read_csv("figure2_input.csv", show_col_types = FALSE)

# Ensure diagnosis is an ordered factor for consistent legend ordering
df$diagnosis.tp2 <- factor(df$diagnosis.tp2, levels = c("HC", "MCI", "D"))


# --- 2. Define plot specifications -------------------------------------------
# Three panels: each entry specifies the residualized predictor (x) and
# cognitive outcome (y).
target_pairs <- list(
  list(pred = "Anterior_tp1_resid", dv = "Memory_change"),
  list(pred = "Medial_tp1_resid",   dv = "Memory_change"),
  list(pred = "Anterior_tp1_resid", dv = "ExecFunc_change")
)

# Human-readable axis labels
clean_labels <- c(
  "Memory_change"        = "Memory",
  "ExecFunc_change"      = "Executive Function",
  "Anterior_tp1_resid"   = "Anterior Thalamus (Adjusted Residuals)",
  "Medial_tp1_resid"     = "Medial Thalamus (Adjusted Residuals)"
)

# Diagnostic group marker shapes and fills (consistent with Figure 1):
#   HC  : filled circle  (shape 21, fill black)
#   MCI : open triangle  (shape 2,  fill NA)
#   D   : filled square  (shape 22, fill grey60)
diag_shapes <- c("HC" = 21, "MCI" = 2, "D" = 22)
diag_fills  <- c("HC" = "black", "MCI" = NA, "D" = "grey60")


# --- 3. Build each panel -----------------------------------------------------
plot_list <- list()

for (pair in target_pairs) {
  pred <- pair$pred
  dv   <- pair$dv

  p <- ggplot(df, aes(x = .data[[pred]], y = .data[[dv]])) +

    # Overall regression line with 95% CI (single line across all groups,
    # consistent with the non-significant brain × diagnosis interactions)
    geom_smooth(method = "lm", se = TRUE,
                color = "black", fill = "grey80", linewidth = 0.8) +

    # Data points annotated by diagnostic group at follow-up
    geom_point(aes(shape = diagnosis.tp2, fill = diagnosis.tp2),
               size = 2.5, color = "black", stroke = 0.7) +

    scale_shape_manual(values = diag_shapes, name = "Diagnosis") +
    scale_fill_manual(values  = diag_fills,  name = "Diagnosis") +

    guides(
      shape = guide_legend(override.aes = list(
        shape = c(21, 2, 22),
        fill  = c("black", NA, "grey60")
      )),
      fill = "none"
    ) +

    labs(
      x = clean_labels[pred],
      y = clean_labels[dv]
    ) +

    theme_classic() +
    theme(
      axis.title       = element_text(size = 12),
      axis.text        = element_text(size = 10),
      legend.position  = "bottom",
      legend.title     = element_text(size = 10),
      legend.text      = element_text(size = 9)
    )

  plot_list[[length(plot_list) + 1]] <- p
}


# --- 4. Assemble and save the figure -----------------------------------------
# Three panels in a single row with bold lowercase panel tags (a, b, c)
final_figure <- wrap_plots(plot_list, ncol = 3) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold"))

ggsave("figure2.png",
       plot   = final_figure,
       width  = 12,
       height = 5,
       dpi    = 300)

message("Figure 2 saved to figure2.png")

# =============================================================================
# End of script
# =============================================================================
