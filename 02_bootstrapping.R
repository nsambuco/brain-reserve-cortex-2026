# =============================================================================
# Script:  02_bootstrapping.R
# Study:   Brain reserve and cognitive trajectories — Sambuco et al., Cortex
# Purpose: Assess the stability of LASSO-selected MRI predictors via
#          non-parametric bootstrapping.
#
# Rationale:
#   LASSO variable selection is sensitive to the specific sample used for
#   fitting. A predictor that appears reliably across many bootstrap resamples
#   is a more trustworthy finding than one selected in only a handful. This
#   script quantifies that stability by:
#     1. Drawing B bootstrap resamples (with replacement) from the full dataset.
#     2. Running LASSO on each resample to obtain a coefficient vector.
#     3. Summarizing the distribution of coefficients: mean, bootstrap SE,
#        and 95% percentile confidence interval.
#   Predictors whose 95% CI excludes zero are flagged as "Significant".
#
#   NOTE: This script provides a stability check complementary to the main
#   cross-validation analysis (01_LASSO_OLS_kfold.R). It is not used to
#   generate the primary inferential results reported in the manuscript;
#   those come from the OLS p-values in the cross-validation script.
#
# Input:   complete_dataset.csv  (same file used in 01_LASSO_OLS_kfold.R)
# Output:  bootstrap_lasso_all_DVs_results.csv
#            - One row per DV × predictor
#            - Columns: DV, Predictor, Mean_Coefficient, BootSE,
#                       CI_Lower (2.5th pct), CI_Upper (97.5th pct), Significant
#
# Authors: Nicola Sambuco et al.
# Contact: nicola.sambuco@uniba.it
# =============================================================================


# --- 0. Required packages ----------------------------------------------------
library(glmnet)  # LASSO / elastic-net regularized regression


# --- 1. Load data ------------------------------------------------------------
# See 01_LASSO_OLS_kfold.R for a full description of the dataset structure.
data <- read.csv("complete_dataset.csv")


# --- 2. Define predictors and build the design matrix ------------------------
# Columns 133–175 contain the 43 bilateral-averaged MRI volume predictors.
predictor_names <- names(data)[133:175]

# Covariates (age, sex, TIV) are always included; LASSO can only penalize
# the MRI volumes (columns 133–175).
all_predictors <- c("PTDOBYY", "PTGENDER", "TIV", predictor_names)

# Build numeric design matrix with dummy coding; remove intercept column
# (glmnet adds its own intercept internally).
x <- model.matrix(
  as.formula(paste("~", paste(all_predictors, collapse = " + "))),
  data = data
)[, -1]


# --- 3. Specify cognitive outcomes -------------------------------------------
dv_list <- c(
  "g_factor_change",          # General cognitive factor (CFA-derived)
  "ExecFunc_change",          # Executive function composite
  "ComplexAttention_change",  # Complex attention composite
  "Language_change",          # Language / semantic fluency composite
  "Memory_change"             # Memory composite (RAVLT delayed recall + recognition)
)


# --- 4. Bootstrap settings ---------------------------------------------------
# B = number of bootstrap resamples.
# The published analysis used B = 1000. B = 100 is set here for faster
# execution when exploring the code; increase to 1000 to reproduce
# the exact published stability estimates. Results stabilize around B = 500.
B <- 1000

set.seed(123)  # Set seed for full reproducibility of bootstrap results


# --- 5. Main loop: iterate over dependent variables --------------------------
# All results are accumulated in a single data frame for easy export.
combined_bootstrap_results <- data.frame()

for (dv in dv_list) {

  cat("Analyzing DV:", dv, "\n")

  # Extract the outcome vector for the current DV
  y <- data[[dv]]

  # -------------------------------------------------------------------------
  # Step A: Fit LASSO on the full sample to determine coefficient dimensions
  #
  # This is used only to learn the size and names of the coefficient vector
  # (i.e., how many predictors remain after dummy coding). The full-sample
  # lambda is not used for inference.
  # -------------------------------------------------------------------------
  cv_fit_full    <- cv.glmnet(x, y, family = "gaussian", alpha = 1)
  best_lambda_full <- cv_fit_full$lambda.min
  coef_full      <- coef(cv_fit_full, s = best_lambda_full)
  ncoef          <- length(coef_full)  # includes intercept

  # Pre-allocate a matrix to store bootstrap coefficient estimates
  # Rows = predictors (including intercept); Columns = bootstrap resamples
  boot_coefs          <- matrix(NA, nrow = ncoef, ncol = B)
  rownames(boot_coefs) <- rownames(coef_full)

  n <- nrow(x)

  # -------------------------------------------------------------------------
  # Step B: Bootstrap loop
  # Each iteration draws a resample of size n with replacement and fits
  # a new LASSO model. Because both the lambda selection (via internal CV)
  # and the final model are refitted on each resample, the resulting
  # distribution of coefficients captures the joint uncertainty in predictor
  # selection and effect size estimation.
  # -------------------------------------------------------------------------
  for (b in 1:B) {

    # Draw bootstrap resample indices (with replacement)
    idx    <- sample(1:n, size = n, replace = TRUE)
    x_boot <- x[idx, ]
    y_boot <- y[idx]

    # Select optimal lambda via cross-validation on the bootstrap resample
    cv_fit_boot    <- cv.glmnet(x_boot, y_boot, family = "gaussian", alpha = 1)
    best_lambda_boot <- cv_fit_boot$lambda.min

    # Fit LASSO at the bootstrap-optimal lambda and store the full coefficient
    # vector (zero-valued coefficients indicate predictors not selected in
    # this resample, which is the desired behavior for computing selection
    # frequency implicitly through the mean).
    lasso_boot     <- glmnet(x_boot, y_boot, family = "gaussian",
                             alpha = 1, lambda = best_lambda_boot)
    boot_coefs[, b] <- as.vector(coef(lasso_boot))

  }  # end bootstrap loop

  # -------------------------------------------------------------------------
  # Step C: Summarize the bootstrap distribution for each predictor
  # -------------------------------------------------------------------------

  # Mean coefficient across resamples. For predictors frequently shrunk to
  # zero, this will be close to zero (attenuated toward null).
  mean_coef <- apply(boot_coefs, 1, mean)

  # Bootstrap standard error: SD of the coefficient across resamples.
  boot_se   <- apply(boot_coefs, 1, sd)

  # Percentile 95% confidence interval: empirical 2.5th and 97.5th quantiles.
  # Does not assume normality of the sampling distribution.
  ci_lower  <- apply(boot_coefs, 1, quantile, probs = 0.025)
  ci_upper  <- apply(boot_coefs, 1, quantile, probs = 0.975)

  # Assemble results for this DV
  dv_results <- data.frame(
    DV               = rep(dv, length(mean_coef)),
    Predictor        = rownames(boot_coefs),
    Mean_Coefficient = mean_coef,
    BootSE           = boot_se,
    CI_Lower         = ci_lower,
    CI_Upper         = ci_upper,
    stringsAsFactors = FALSE
  )

  # Remove the intercept row (not of substantive interest here)
  dv_results <- dv_results[dv_results$Predictor != "(Intercept)", ]

  # Flag predictors whose 95% CI does not include zero.
  # CI_Lower > 0  : consistently positive effect across resamples
  # CI_Upper < 0  : consistently negative effect across resamples
  # Otherwise     : interval spans zero → "No" (insufficient stability)
  dv_results$Significant <- ifelse(
    dv_results$CI_Lower > 0 | dv_results$CI_Upper < 0,
    "Yes", "No"
  )

  # Append this DV's results to the combined output
  combined_bootstrap_results <- rbind(combined_bootstrap_results, dv_results)

  cat("Finished analyzing DV:", dv, "\n")
  cat("-------------------------------------------------------\n")

}  # end DV loop


# --- 6. Save combined results ------------------------------------------------
output_file <- "bootstrap_lasso_all_DVs_results.csv"
write.csv(combined_bootstrap_results, file = output_file, row.names = FALSE)
cat("Combined bootstrap LASSO results saved to", output_file, "\n")

# =============================================================================
# End of script
# =============================================================================
