# Brain Reserve and Cognitive Trajectories
## Code and Data — Sambuco et al., *Cortex* (2025)

**Title:** Brain reserve and cognitive trajectories: Baseline volumetry of the
lateral ventricles, hippocampus, and thalamic nuclei predicts future cognitive
trajectories more robustly than atrophy rate

**Journal:** *Cortex*

**Authors:** Nicola Sambuco, Giorgia F. Scaramuzzi, Daphne Gasparre,
Ester Cornacchia, Aurora Bonvino, Linda A. Antonucci, Giulio Pergola,
Paolo Taurisano

**Affiliation:** Department of Translational Biomedicine and Neuroscience,
University of Bari Aldo Moro, Bari, Italy

**Correspondence:** nicola.sambuco@uniba.it

---

## Repository Contents

```
.
├── README.md
├── scripts/
│   ├── 01_LASSO_OLS_kfold.R     # Main variable selection analysis
│   ├── 02_bootstrapping.R        # Bootstrap stability analysis
│   ├── 03_figure1.R              # Figure 1: brain-cognition scatter plots
│   ├── 04_figure2.R              # Figure 2: thalamic subregion scatter plots
│   ├── 05_figure3.R              # Figure 3: MCI conversion g-factor panels
│   └── 06_figure4.R              # Figure 4: ROC, calibration, DCA
└── data/
    ├── figure1_input.csv         # Input data for Figure 1
    ├── figure2_input.csv         # Input data for Figure 2
    ├── figure3_input.csv         # Input data for Figure 3
    └── figure4_input.csv         # Input data for Figure 4
```

**Running the scripts:** Place each figure script and its corresponding input
CSV in the same working directory, or set your R working directory accordingly
(`setwd()`). Scripts read input files by filename only — no subfolder paths
are assumed.

---

## Data Availability

The raw neuroimaging and neuropsychological data used in this study are not
included in this repository. They are drawn from the **Alzheimer's Disease
Neuroimaging Initiative (ADNI)** database (adni.loni.usc.edu) and are
available to qualified researchers upon registration and approval of a
Data Use Agreement with the ADNI/LONI platform.

The figure input CSV files included in this repository contain
pre-processed, anonymized summary data sufficient to reproduce the manuscript
figures. Participant identifiers are not included in these files in compliance
with the ADNI Data Use Agreement, which prohibits public redistribution of
participant-level identifiers. Researchers who require the original ADNI
participant IDs — for example, to link these data to other ADNI variables —
may contact the corresponding author,
**Nicola Sambuco (nicola.sambuco@uniba.it)**, upon reasonable request and
subject to their own active ADNI Data Use Agreement.

The full raw dataset and additional processing scripts are similarly available
from the corresponding author upon reasonable request.

---

## Input Data Files

### `figure1_input.csv` — Full sample (N = 75)

Brain volumes have been residualized (internally studentized residuals,
equivalent to `rstandard()` in R) by regressing each measure against age,
sex, and TIV in the full sample. No raw MRI volumes or demographics are
included.

| Column | Description |
|--------|-------------|
| `diagnosis.tp2` | Diagnostic group at follow-up: HC / MCI / D |
| `g_factor_change` | Change in general cognitive factor (T2 − T1) |
| `ExecFunc_change` | Change in executive function composite |
| `ComplexAttention_change` | Change in complex attention composite |
| `Memory_change` | Change in memory composite |
| `LateralVentricles_resid` | Lateral ventricle volume residuals (age, sex, TIV removed) |
| `Hippocampus_resid` | Hippocampal volume residuals |
| `Thalamus_resid` | Total thalamic volume residuals |

---

### `figure2_input.csv` — Full sample (N = 75)

Thalamic subregion volumes are residualized using ordinary OLS residuals
(`residuals()` in R), regressing out age, sex, visit interval, and TIV.

| Column | Description |
|--------|-------------|
| `diagnosis.tp2` | Diagnostic group at follow-up: HC / MCI / D |
| `Memory_change` | Change in memory composite (T2 − T1) |
| `ExecFunc_change` | Change in executive function composite |
| `Anterior_tp1_resid` | Anterior thalamic volume residuals (age, sex, visit, TIV removed) |
| `Medial_tp1_resid` | Medial thalamic volume residuals |

---

### `figure3_input.csv` — MCI subsample (N = 41)

Includes raw g-factor composite scores (CFA-derived from min-max normalized
neuropsychological subtests) and the covariates required to refit the ANCOVA
model for Panel C.

| Column | Description |
|--------|-------------|
| `MCI_conversion` | 0 = Non-Converter, 1 = Converter |
| `g_factor_tp1` | g-factor score at baseline |
| `g_factor_tp2` | g-factor score at follow-up |
| `PTDOBYY` | Birth year (age proxy; covariate for Panel C ANCOVA) |
| `PTGENDER` | Sex: F / M (covariate for Panel C ANCOVA) |
| `TIV` | Total intracranial volume, cm³ (covariate for Panel C ANCOVA) |

---

### `figure4_input.csv` — MCI subsample (N = 41)

Brain volumes are raw (not residualized) because the logistic model,
calibration analysis, and decision curve analysis all refit the model
internally and require the original predictors alongside covariates.

| Column | Description |
|--------|-------------|
| `MCI_conversion` | 0 = Non-Converter, 1 = Converter |
| `csf.Lateralventricleexcludingtemporalhorn` | Baseline lateral ventricle volume, cm³ |
| `TLhippocampus` | Baseline hippocampal volume, cm³ |
| `thalamus` | Baseline total thalamic volume, cm³ |
| `PTDOBYY` | Birth year (age proxy) |
| `PTGENDER` | Sex: F / M |
| `TIV` | Total intracranial volume, cm³ |

---

## Analysis Scripts

### `01_LASSO_OLS_kfold.R` — Main variable selection analysis

Implements a hybrid LASSO + OLS approach within a stratified 10-fold
cross-validation framework to identify structural MRI predictors of
longitudinal cognitive change across five domains (g factor, executive
function, complex attention, language, memory).

Within each training fold, LASSO regularization (`glmnet`) selects a sparse
predictor subset; the selected predictors are then re-entered into an OLS
model to obtain unbiased effect estimates and p-values. Held-out test-fold
predictions are used to compute RMSE. Results are aggregated across folds:
selection frequency, average coefficient, sign consistency, and significance
frequency.

**Input:** `complete_dataset.csv` (full ADNI dataset; not distributed — see Data Availability)
**Outputs:**
- `10fold_cv_performance_hybrid.csv` — per-outcome average RMSE
- `10fold_cv_coefficients_hybrid.csv` — fold-level OLS coefficients
- `aggregated_cv_coefficients_summary.csv` — summary statistics across folds

---

### `02_bootstrapping.R` — Bootstrap stability analysis

Assesses the stability of LASSO-selected predictors using B = 100
non-parametric bootstrap resamples. For each resample, a LASSO model with
independently cross-validated lambda is fitted. The resulting coefficient
distribution provides bootstrap standard errors and 95% percentile confidence
intervals. Predictors whose CI excludes zero are flagged as stable.

**Input:** `complete_dataset.csv` (not distributed — see Data Availability)
**Output:** `bootstrap_lasso_all_DVs_results.csv`

---

### `03_figure1.R` — Figure 1

Six-panel scatter plot grid. Each panel shows a residualized brain volume
(x-axis) against a cognitive change score (y-axis), with a single overall
regression line and 95% CI (no group-specific lines, as brain × diagnosis
interactions were non-significant). Data points are annotated by diagnostic
group: filled circle = HC, open triangle = MCI, filled square = D.

**Input:** `figure1_input.csv`
**Output:** `figure1.png` (10 × 10 in, 300 dpi)

---

### `04_figure2.R` — Figure 2

Three-panel scatter plot row showing baseline thalamic subregion volumes
(adjusted residuals) against memory and executive function change. Panel tags
are bold lowercase (a, b, c). Marker styles are consistent with Figure 1.

**Input:** `figure2_input.csv`
**Output:** `figure2.png` (12 × 5 in, 300 dpi)

---

### `05_figure3.R` — Figure 3

Three-panel figure for the MCI subsample. Panels A and B are boxplots of
g-factor at baseline and follow-up respectively; Panel C shows ANCOVA-
estimated marginal means of g-factor at follow-up after controlling for
baseline performance, age, sex, and TIV.

**Input:** `figure3_input.csv`
**Output:** `figure3.png` (15 × 5 in, 300 dpi)

---

### `06_figure4.R` — Figure 4

Three-panel model evaluation figure for MCI conversion prediction. The left
panel is the ROC curve; the top-right is a bias-corrected calibration plot
(1000 bootstrap repetitions via `rms::calibrate()`); the bottom-right is a
Decision Curve Analysis (`rmda`). All panels are assembled into a single PNG
using base R `layout()`. A summary text file with AUC, 95% CI, and mean
calibration error is also saved.

**Input:** `figure4_input.csv`
**Outputs:**
- `figure4.png` (12 × 8 in, 300 dpi)
- `ROC_Calibration_DCA_Summary.txt`

---

## Software Requirements

All analyses were conducted in **R** (version 4.x or later).

| Package   | Min. version | Used in   | Purpose |
|-----------|-------------|-----------|---------|
| glmnet    | 4.1  | 01, 02    | LASSO regularization |
| car       | 3.1  | 01        | Regression utilities |
| dplyr     | 1.1  | 01, 02    | Data aggregation |
| ggplot2   | 3.4  | 03–05     | Figure generation |
| ggpubr    | 0.6  | 03–05     | Figure assembly and significance brackets |
| patchwork | 1.1  | 04        | Multi-panel layout |
| emmeans   | 1.8  | 05        | Estimated marginal means |
| readr     | 2.1  | 03–06     | CSV import |
| pROC      | 1.18 | 06        | ROC curve and AUC |
| rms       | 6.7  | 06        | Logistic regression and calibration |
| rmda      | 1.6  | 06        | Decision curve analysis |

Install all at once:

```r
install.packages(c("glmnet", "car", "dplyr", "ggplot2", "ggpubr",
                   "patchwork", "emmeans", "readr", "pROC", "rms", "rmda"))
```

---

## Citation

If you use this code or data in your work, please cite:

> Sambuco N, Scaramuzzi GF, Gasparre D, Cornacchia E, Bonvino A,
> Antonucci LA, Pergola G, Taurisano P. Brain reserve and cognitive
> trajectories: Baseline volumetry of the lateral ventricles, hippocampus,
> and thalamic nuclei predicts future cognitive trajectories more robustly
> than atrophy rate. *Cortex* (2025).

---

## ADNI Acknowledgement

Data collection and sharing for this project was funded by the Alzheimer's
Disease Neuroimaging Initiative (ADNI; NIH Grant U01 AG024904) and DOD ADNI
(Department of Defense award W81XWH-12-2-0012). A complete listing of ADNI
investigators is provided in the manuscript Supplementary Material.

---

## License

The code in this repository is released under the **MIT License**.
See `LICENSE` for details.

The data files in `data/` are derived from ADNI and are subject to the ADNI
Data Use Agreement. They are shared here solely for the purpose of reproducing
the figures in the associated manuscript.
