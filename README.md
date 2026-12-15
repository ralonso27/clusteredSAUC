# clusteredSAUC

**Calibrated Two-Stage Shifted AUC Tests for Paired Clustered ROC Curves**

`clusteredSAUC` implements nonparametric estimation and calibrated sequential hypothesis testing for comparing paired diagnostic biomarkers under clustered or longitudinal designs. The methodology extends the shifted area under the ROC curve (sAUC) and partial shifted AUC (psAUC) to correlated data using weighted empirical ROC processes, closed-form subject-level influence functions derived via the functional delta method, and a stratified subject-level cluster bootstrap.

## Installation

You can install the development version from GitHub with:

```r
# install.packages("remotes")
remotes::install_github("ralonsos/clusteredSAUC")
```

## Main Features

- **Dual Weighting Schemes (`weights = "subject"` vs. `"observation"`):**
  - `weights = "subject"` assigns equal total weight $(n_g m_{gi})^{-1}$ to each subject/cluster, preventing bias under **informative cluster sizes** (e.g., patients with more severe disease having shorter follow-up or more lesions).
  - `weights = "observation"` assigns equal weight $N_g^{-1}$ to every individual reading, maximizing efficiency when cluster sizes are non-informative.
- **Calibrated Two-Stage Testing (`clustered_sauc_test()`):**
  - **Stage 1:** Tests global AUC difference ($\Delta\mathrm{AUC}$).
  - **Stage 2:** Tests vertically shifted area ($\Delta\mathrm{sAUC}(\delta)$) to detect crossing or shape-differing ROC curves when global AUCs are similar.
  - Controls family-wise Type I error at nominal $\alpha$ via the joint bivariate normal critical value $c_\alpha(\hat{\rho}_{12})$.
- **Variance Estimation (`variance = "analytic"` or `"bootstrap"`):**
  - Closed-form subject-level influence components or stratified subject-level cluster bootstrap.
- **Regional Specificity Analysis (`clustered_psauc_regions()`):**
  - Evaluates partial AUC ($\mathrm{pAUC}$) and partial shifted AUC ($\mathrm{psAUC}$) across multiple false positive rate intervals $[t_1, t_2]$ with Holm–Bonferroni multiplicity adjustment.

## Reproducible Example: Longitudinal Primary Biliary Cholangitis (PBC)

The example below reproduces the longitudinal clinical application (`survival::pbcseq`, $n = 312$ patients, $1,945$ visits) comparing serum bilirubin (`bili`) and aspartate aminotransferase (`ast`):

```r
library(clusteredSAUC)
library(survival)

data("pbcseq", package = "survival")
pbc_clean <- subset(pbcseq, !is.na(bili) & !is.na(ast))
status <- as.integer(pbc_clean$status %in% c(1, 2))

# 1. Global two-stage comparison under subject-level weighting (delta = 0.25)
fit_subj <- clustered_sauc_test(
  marker1 = pbc_clean$bili,
  marker2 = pbc_clean$ast,
  status = status,
  cluster = pbc_clean$id,
  delta = 0.25,
  weights = "subject",
  variance = "analytic"
)
print(fit_subj)

# 2. Plot empirical and shifted ROC curves
par(mfrow = c(1, 2))
plot(fit_subj, shifted = FALSE)
plot(fit_subj, shifted = TRUE)

# 3. Regional specificity comparison with Holm-Bonferroni correction
reg_res <- clustered_psauc_regions(
  marker1 = pbc_clean$bili,
  marker2 = pbc_clean$ast,
  status = status,
  cluster = pbc_clean$id,
  intervals = list(c(0.00, 0.20), c(0.20, 0.50)),
  delta = 0.25,
  weights = "subject"
)
print(reg_res)
```

## Reference

Alonso Sanz, R. (2026). *Comparison of Paired ROC Curves under Clustered Data via a Calibrated Two-Stage Shifted AUC Procedure*. Department of Statistics and Operations Research, Universidad Complutense de Madrid.