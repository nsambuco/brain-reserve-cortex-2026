# =============================================================================
# Script:  06_figure4.R
# Study:   Brain reserve and cognitive trajectories — Sambuco et al., Cortex
# Purpose: Reproduce Figure 4 of the manuscript.
#
# Figure 4 is a 3-panel figure evaluating the logistic regression model
# for MCI-to-dementia conversion using baseline brain volumes:
#
#   Panel (left):         ROC curve with AUC
#   Panel (top right):    Calibration plot (bias-corrected, 1000 bootstrap reps)
#   Panel (bottom right): Decision Curve Analysis (DCA)
#
# The logistic model predicts MCI_conversion from lateral ventricle volume,
# hippocampal volume, thalamic volume, and demographic covariates
# (age, sex, TIV). All three analyses refit or reference this model.
#
# Input:
#   figure4_input.csv  (place in the same directory as this script)
#     Columns (N = 41, MCI subsample only):
#       - participant_id                          : anonymous participant number
#       - MCI_conversion                          : 0 = Non-Converter, 1 = Converter
#       - csf.Lateralventricleexcludingtemporalhorn : baseline lateral ventricle
#                                                   volume (cm³, bilateral avg)
#       - TLhippocampus                           : baseline hippocampal volume (cm³)
#       - thalamus                                : baseline thalamic volume (cm³)
#       - PTDOBYY                                 : birth year (age proxy)
#       - PTGENDER                                : sex (F / M)
#       - TIV                                     : total intracranial volume (cm³)
#
#     NOTE: Unlike Figures 1–2, residuals cannot be pre-computed here because
#     the calibration and DCA require refitting the full logistic model.
#     Brain volumes and covariates are included for that purpose only.
#     The raw ADNI dataset is not distributed here; see README.md for access.
#
# Output:
#   figure4.png  (300 dpi, 12 x 8 inches)
#                Left panel = ROC; top-right = calibration; bottom-right = DCA
#
# Authors: Nicola Sambuco et al.
# Contact: nicola.sambuco@uniba.it
# =============================================================================


# --- 0. Required packages ----------------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))

required_packages <- c("readr", "pROC", "rms", "rmda")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}


# --- 1. Load pre-processed figure input data ---------------------------------
df <- readr::read_csv("figure4_input.csv", show_col_types = FALSE)

# Outcome must be numeric (0/1) for pROC, rms, and rmda
df$MCI_conversion <- as.numeric(as.character(df$MCI_conversion))
df$PTGENDER       <- as.factor(df$PTGENDER)

# Working data frame: only model variables (drop participant_id)
df_model <- df[, c("MCI_conversion",
                   "csf.Lateralventricleexcludingtemporalhorn",
                   "TLhippocampus", "thalamus",
                   "PTDOBYY", "PTGENDER", "TIV")]
df_model <- na.omit(df_model)


# --- 2. Fit logistic regression model ----------------------------------------
# Predictors: lateral ventricles + hippocampus + thalamus + age + sex + TIV
model <- glm(MCI_conversion ~ ., data = df_model, family = binomial)
prob  <- predict(model, type = "response")


# --- 3. Compute ROC and AUC --------------------------------------------------
roc_obj <- pROC::roc(df_model$MCI_conversion, prob, ci = TRUE)
auc_val <- pROC::auc(roc_obj)
auc_ci  <- pROC::ci.auc(roc_obj)

cat(sprintf("AUC: %.3f (95%% CI: %.3f - %.3f)\n",
            auc_val, auc_ci[1], auc_ci[3]))


# --- 4. Calibration model (rms) ----------------------------------------------
# lrm() requires x = TRUE, y = TRUE for calibrate() to work.
# B = 1000 bootstrap repetitions for bias correction.
cal_model <- rms::lrm(MCI_conversion ~ ., data = df_model, x = TRUE, y = TRUE)
set.seed(42)
cal       <- rms::calibrate(cal_model, method = "boot", B = 1000)


# --- 5. Decision Curve Analysis ----------------------------------------------
predictors_dca <- names(df_model)[names(df_model) != "MCI_conversion"]
formula_dca    <- as.formula(
  paste("MCI_conversion ~", paste(predictors_dca, collapse = " + "))
)

dca_results <- rmda::decision_curve(
  formula_dca,
  data                 = df_model,
  family               = binomial,
  thresholds           = seq(0, 1, by = 0.01),
  confidence.intervals = 0.95
)


# --- 6. Assemble combined figure ---------------------------------------------
# Layout: ROC occupies the full left column (rows 1-2);
#         calibration = top right; DCA = bottom right.
# This matches the layout of the published Figure 4.

png("figure4.png", width = 12, height = 8, units = "in", res = 300)

layout(matrix(c(1, 2,
                1, 3), nrow = 2, byrow = TRUE))

# --- Panel left: ROC curve ---
par(mar = c(5, 5, 4, 2))
plot(roc_obj,
     main = "ROC Curve",
     col  = "black",
     lwd  = 2)

# --- Panel top-right: Calibration plot ---
par(mar = c(5, 5, 4, 2))
plot(cal, main = "Calibration Plot")

# --- Panel bottom-right: Decision Curve ---
par(mar = c(5, 5, 4, 2))
rmda::plot_decision_curve(
  dca_results,
  curve.names          = "Combined Model",
  standardize          = FALSE,
  confidence.intervals = TRUE,
  legend.position      = "topright"
)

dev.off()

cat("Figure 4 saved to figure4.png\n")

# --- 7. Save summary statistics ----------------------------------------------
# Extract the mean absolute calibration error.
# rms::calibrate() computes and prints this internally; we capture it here
# rather than indexing the calibrate matrix directly, since column names
# vary across rms versions (rms >= 7.0 changed the internal structure).
cal_output   <- capture.output(print(cal))
mae_line     <- grep("Mean absolute error", cal_output, value = TRUE)
if (length(mae_line) > 0) {
  mean_abs_err <- as.numeric(
    regmatches(mae_line, regexpr("[0-9]+\\.[0-9]+", mae_line))[1]
  )
} else {
  # Fallback: try common column name variants
  cal_cols <- colnames(cal)
  cal_col  <- intersect(c("calibrated.corrected", "calibrated"), cal_cols)[1]
  mean_abs_err <- if (!is.na(cal_col)) {
    mean(abs(cal[, cal_col] - cal[, "predy"]), na.rm = TRUE)
  } else NA_real_
}

sink("ROC_Calibration_DCA_Summary.txt")
cat("AUC:", round(auc_val, 3), "\n")
cat("AUC 95% CI:", round(auc_ci[1], 3), "-", round(auc_ci[3], 3), "\n")
cat("Calibration mean absolute error:", round(mean_abs_err, 3), "\n")
sink()

cat("Summary saved to ROC_Calibration_DCA_Summary.txt\n")

# =============================================================================
# End of script
# =============================================================================
