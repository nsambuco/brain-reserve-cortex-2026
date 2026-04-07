# =============================================================================
# Script:  01_LASSO_OLS_kfold.R
# Study:   Brain reserve and cognitive trajectories — Sambuco et al., Cortex
# Purpose: Identify structural MRI predictors of longitudinal cognitive change
#          using a hybrid LASSO variable-selection + OLS inference approach
#          within a stratified 10-fold cross-validation framework.
#
# Overview of the analysis pipeline:
#   1. For each of five cognitive change outcomes (g factor, executive function,
#      complex attention, language, memory), the data are split into 10 folds.
#   2. Within each training fold, LASSO regularization (via glmnet) selects
#      a sparse subset of MRI predictors by penalizing coefficient magnitudes.
#   3. The selected predictors are then entered into an ordinary least-squares
#      (OLS) regression fitted on the same training fold, yielding interpretable
#      effect estimates and p-values unbiased by the LASSO shrinkage.
#   4. The OLS model is used to predict cognitive outcomes in the held-out test
#      fold; root-mean-squared error (RMSE) quantifies predictive accuracy.
#   5. Coefficients across the 10 folds are aggregated to assess selection
#      frequency (reliability) and significance frequency (consistency).
#
# Input:   complete_dataset.csv  (one row per participant; columns described below)
# Outputs:
#   - 10fold_cv_performance_hybrid.csv       : per-DV average RMSE
#   - 10fold_cv_coefficients_hybrid.csv      : fold-level OLS coefficients
#   - aggregated_cv_coefficients_summary.csv : summary statistics across folds
#
# Authors: Nicola Sambuco et al.
# Contact: nicola.sambuco@uniba.it
# =============================================================================


# --- 0. Required packages ----------------------------------------------------
# glmnet : LASSO / elastic-net regularized regression
# dplyr  : Data manipulation and aggregation of fold-level results

library(glmnet)
library(dplyr)


# --- 1. Load data ------------------------------------------------------------
# The dataset contains one row per participant (N = 75) and includes:
#   - Demographic covariates : PTDOBYY (birth year ≈ age proxy), PTGENDER
#   - TIV                    : total intracranial volume (cm³), used as a
#                              covariate to account for head-size differences
#   - MRI volumes (cols 133–175): bilateral-averaged gray-matter, lateral
#     ventricle, hippocampal, and thalamic subregion volumes (cm³) extracted
#     via CAT12 (Hammers atlas) and THOMAS (thalamic nuclei)
#   - Cognitive change scores: normalized T2 − T1 for each domain

data <- read.csv("complete_dataset.csv")


# --- 2. Define predictors and build the design matrix ------------------------
# Columns 133–175 contain the 43 MRI volume predictors (bilateral averages).
predictor_names <- names(data)[133:175]

# Combine covariates and MRI predictors into a single predictor set.
# Covariates (age, sex, TIV) are always included in the model so that LASSO
# can only penalize and remove the MRI volumes.
all_predictors <- c("PTDOBYY", "PTGENDER", "TIV", predictor_names)

# model.matrix() handles factor coding (e.g., PTGENDER → dummy variable
# PTGENDERM) and returns a numeric matrix suitable for glmnet.
# The [, -1] removes the intercept column (glmnet adds its own).
x_full    <- model.matrix(
  as.formula(paste("~", paste(all_predictors, collapse = " + "))),
  data = data
)[, -1]

# Keep a data-frame version for use in OLS (lm), which requires named columns.
x_df_full <- as.data.frame(x_full)


# --- 3. Specify cognitive outcomes (dependent variables) ---------------------
# Each DV is a relative change score: (min-max normalized T2) − (min-max
# normalized T1). Negative values indicate relative decline.
dv_list <- c(
  "g_factor_change",          # General cognitive factor (CFA-derived)
  "ExecFunc_change",          # Executive function composite
  "ComplexAttention_change",  # Complex attention composite
  "Language_change",          # Language / semantic fluency composite
  "Memory_change"             # Memory composite (RAVLT delayed recall + recognition)
)


# --- 4. Set up stratified 10-fold cross-validation ---------------------------
folds <- 10
n     <- nrow(data)
set.seed(123)  # Set seed for reproducibility

# Fold assignment is stratified by baseline diagnostic group (HC / MCI / Dementia)
# to ensure each fold contains a representative proportion of clinical severity.
# This approach mirrors the published analysis (see Supplementary Table 1) and
# prevents unrepresentative training sets (e.g., folds lacking any dementia cases).
# Stratification is implemented by cycling fold labels within each diagnostic
# group separately, then combining them in the original row order of the dataset.

diag_var <- data$diagnosis.tp1  # use baseline diagnosis for stratification
groups   <- unique(diag_var)

fold_indices <- integer(n)
for (g in groups) {
  idx_g <- which(diag_var == g)
  n_g   <- length(idx_g)
  # Shuffle within group, then assign fold labels cyclically
  shuffled <- sample(idx_g)
  fold_indices[shuffled] <- rep_len(1:folds, n_g)
}


# --- 5. Initialize result containers -----------------------------------------
cv_performance_list <- list()   # Will store per-DV average RMSE
cv_coef_list        <- list()   # Will store fold-level OLS coefficients


# --- 6. Main loop: iterate over dependent variables --------------------------
for (dv in dv_list) {

  cat("Processing DV:", dv, "\n")

  rmse_folds     <- numeric(folds)  # RMSE for each of the 10 folds
  fold_coef_list <- list()          # OLS coefficients for each fold

  # --- 6a. Inner loop: iterate over folds ------------------------------------
  for (k in 1:folds) {

    # Partition into training (9 folds) and test (1 fold) sets
    train_idx <- which(fold_indices != k)
    test_idx  <- which(fold_indices == k)

    # Extract the outcome variable for the current DV
    y_train <- data[[dv]][train_idx]
    y_test  <- data[[dv]][test_idx]

    # Subset the design matrix (numeric matrix for glmnet)
    x_train <- x_full[train_idx, ]
    x_test  <- x_full[test_idx, ]

    # Subset the data-frame version (named columns for lm)
    x_df_train <- x_df_full[train_idx, ]
    x_df_test  <- x_df_full[test_idx, ]

    # -------------------------------------------------------------------------
    # Step A: LASSO variable selection on the training set
    #
    # cv.glmnet performs internal cross-validation to select the optimal
    # regularization penalty (lambda). alpha = 1 specifies pure LASSO
    # (vs. ridge or elastic net). lambda.min is the lambda that minimizes
    # cross-validated MSE; it tends to be more liberal than lambda.1se.
    # -------------------------------------------------------------------------
    cv_fit    <- cv.glmnet(x_train, y_train, family = "gaussian", alpha = 1)
    best_lambda <- cv_fit$lambda.min
    cat("  Fold", k, "- Best Lambda:", best_lambda, "\n")

    # Fit the final LASSO model at the selected lambda
    lasso_model <- glmnet(x_train, y_train, family = "gaussian",
                          alpha = 1, lambda = best_lambda)
    lasso_coef  <- coef(lasso_model)

    # Extract non-zero coefficients (i.e., LASSO-selected predictors)
    lasso_coef_df <- data.frame(
      Predictor   = lasso_coef@Dimnames[[1]][lasso_coef@i + 1],
      Coefficient = lasso_coef@x,
      stringsAsFactors = FALSE
    )
    selected_predictors <- lasso_coef_df$Predictor[lasso_coef_df$Coefficient != 0]
    selected_predictors <- selected_predictors[selected_predictors != "(Intercept)"]

    cat("    Selected predictors:",
        if (length(selected_predictors) == 0) "None"
        else paste(selected_predictors, collapse = ", "), "\n")

    # -------------------------------------------------------------------------
    # Step B: OLS regression using only the LASSO-selected predictors
    #
    # Rationale: LASSO shrinks coefficients toward zero, which biases the
    # point estimates and precludes valid inference (p-values, SEs). Refitting
    # an OLS model on the selected predictors restores unbiased estimation and
    # allows standard hypothesis testing. This "post-selection inference"
    # approach is used here for descriptive purposes within each fold.
    # -------------------------------------------------------------------------
    if (length(selected_predictors) == 0) {

      # No predictors selected: fall back to an intercept-only model.
      # Predictions will equal the training-set mean of the outcome.
      ols_model <- lm(y_train ~ 1, data = data[train_idx, ])

      pred_test <- predict(ols_model, newdata = data[test_idx, ])

      coefs_df <- data.frame(
        Fold      = k,
        DV        = dv,
        Predictor = "(Intercept)",
        Estimate  = coef(ols_model)[1],
        Std.Error = NA,
        t.value   = NA,
        p.value   = NA,
        stringsAsFactors = FALSE
      )

    } else {

      # Assemble training data containing only the LASSO-selected predictors
      ols_data_train <- cbind(y = y_train,
                              x_df_train[, selected_predictors, drop = FALSE])

      ols_formula <- as.formula(
        paste("y ~", paste(selected_predictors, collapse = " + "))
      )

      ols_model <- lm(ols_formula, data = ols_data_train)

      # Extract and standardize column names for downstream aggregation
      summ     <- summary(ols_model)
      ols_coefs <- coef(summ)
      colnames(ols_coefs) <- c("Estimate", "Std.Error", "t.value", "p.value")

      coefs_df        <- data.frame(Predictor = rownames(ols_coefs),
                                    ols_coefs,
                                    stringsAsFactors = FALSE)
      coefs_df$Fold   <- k
      coefs_df$DV     <- dv
    }

    # -------------------------------------------------------------------------
    # Step C: Evaluate OLS model predictive performance on the held-out test set
    # -------------------------------------------------------------------------
    if (length(selected_predictors) > 0) {
      test_new  <- x_df_test[, selected_predictors, drop = FALSE]
      pred_test <- predict(ols_model, newdata = test_new)
    }
    # (intercept-only pred_test already set above when no predictors selected)

    # Compute RMSE for this fold
    fold_rmse      <- sqrt(mean((y_test - pred_test)^2))
    rmse_folds[k]  <- fold_rmse
    cat("    Fold", k, "- RMSE:", fold_rmse, "\n")

    # Store fold-level coefficients
    fold_coef_list[[k]] <- coefs_df

  }  # end fold loop

  # Average RMSE across the 10 folds for this DV
  avg_rmse <- mean(rmse_folds)
  cv_performance_list[[dv]] <- data.frame(DV = dv, RMSE = avg_rmse)
  cat("DV:", dv, "- Average RMSE (10-fold):", avg_rmse, "\n\n")

  # Combine fold-level coefficient results for this DV
  cv_coef_list[[dv]] <- do.call(rbind, fold_coef_list)

}  # end DV loop


# --- 7. Compile and save cross-validation results ----------------------------
cv_performance   <- do.call(rbind, cv_performance_list)
cv_coefficients  <- do.call(rbind, cv_coef_list)

write.csv(cv_performance,
          file = "10fold_cv_performance_hybrid.csv", row.names = FALSE)
write.csv(cv_coefficients,
          file = "10fold_cv_coefficients_hybrid.csv", row.names = FALSE)

cat("10-fold CV performance and coefficient summaries saved.\n")


# --- 8. Aggregate coefficients across folds ----------------------------------
# For each DV × predictor combination, summarize across the 10 folds:
#   Selection_Freq  : number of folds in which the predictor was LASSO-selected
#                     (out of 10); higher = more robust/consistent selection
#   Avg_Estimate    : mean OLS coefficient across folds where predictor appeared
#   SD_Estimate     : standard deviation of OLS coefficients across folds
#   Sign_Consistency: "Yes" if the coefficient sign never flipped across folds
#   Significant_Freq: number of folds in which the predictor was significant
#                     at p < .05 in the OLS model (out of 10)

aggregated_results <- cv_coefficients %>%
  group_by(DV, Predictor) %>%
  summarise(
    Selection_Freq   = n(),
    Avg_Estimate     = mean(Estimate, na.rm = TRUE),
    SD_Estimate      = sd(Estimate, na.rm = TRUE),
    Sign_Consistency = if_else(
      min(Estimate, na.rm = TRUE) >= 0 | max(Estimate, na.rm = TRUE) <= 0,
      "Yes", "No"
    ),
    Significant_Freq = sum(p.value < 0.05, na.rm = TRUE),
    .groups = "drop"
  )

print(aggregated_results)

write.csv(aggregated_results,
          file = "aggregated_cv_coefficients_summary.csv", row.names = FALSE)
cat("Aggregated CV coefficient summary saved.\n")

# =============================================================================
# End of script
# =============================================================================
