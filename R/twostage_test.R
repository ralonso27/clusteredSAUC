#' Joint Bivariate Normal Critical Value and P-Value for max(|W1|, |W2|)
#' @keywords internal
biv_max_quantile <- function(rho, alpha = 0.05) {
  rho <- max(min(rho, 1), -1)
  if (abs(rho) > 1 - 1e-7) {
    return(stats::qnorm(1 - alpha / 2))
  }
  R <- matrix(c(1, rho, rho, 1), nrow = 2L)
  res <- mvtnorm::qmvnorm(1 - alpha, tail = "both.tails", sigma = R)
  as.numeric(res$quantile)
}

biv_max_pvalue <- function(z_max, rho) {
  if (!is.finite(z_max)) return(0)
  if (z_max <= 0) return(1)
  rho <- max(min(rho, 1), -1)
  if (abs(rho) > 1 - 1e-7) {
    return(2 * (1 - stats::pnorm(z_max)))
  }
  R <- matrix(c(1, rho, rho, 1), nrow = 2L)
  prob_in <- mvtnorm::pmvnorm(lower = c(-z_max, -z_max), upper = c(z_max, z_max),
                              mean = c(0, 0), sigma = R)
  max(0, min(1, 1 - as.numeric(prob_in)))
}

#' Calibrated Two-Stage Shifted AUC Test for Paired Clustered Data
#'
#' Compares two paired diagnostic biomarkers evaluated on clustered or longitudinal
#' subjects using a calibrated sequential two-stage test based on the area under
#' the ROC curve (AUC) and the vertically shifted AUC (sAUC).
#'
#' @param marker1 Numeric vector of measurements for biomarker 1.
#' @param marker2 Numeric vector of measurements for biomarker 2.
#' @param status Binary disease status vector (0 = non-diseased/control, 1 = diseased/case).
#' @param cluster Vector of subject or cluster identifiers.
#' @param delta Vertical shift parameter in (-1, 1). Default is 0.25.
#' @param fpr_range False positive rate interval \eqn{[t_1, t_2] \subseteq [0, 1]}.
#'   Default \code{c(0, 1)} tests global ROC curves; sub-intervals perform partial
#'   \code{pAUC}/\code{psAUC} testing.
#' @param weights Weighting scheme: \code{"subject"} (cluster-balanced, default) or
#'   \code{"observation"}.
#' @param variance Variance estimation method: \code{"analytic"} (closed-form functional
#'   delta method, default) or \code{"bootstrap"} (stratified subject-level cluster bootstrap).
#' @param alpha Nominal family-wise significance level. Default is 0.05.
#' @param B Number of bootstrap replicates when \code{variance = "bootstrap"}. Default is 500.
#' @param n_grid Number of quadrature grid points over \code{fpr_range}. Default is 2000.
#'
#' @return An object of class \code{"clusteredSAUC"} containing estimates, standard errors,
#'   test statistics, joint critical value, global p-value, and stage-wise decisions.
#' @export
clustered_sauc_test <- function(marker1, marker2, status, cluster,
                                delta = 0.25,
                                fpr_range = c(0, 1),
                                weights = c("subject", "observation"),
                                variance = c("analytic", "bootstrap"),
                                alpha = 0.05,
                                B = 500L,
                                n_grid = 2000L) {
  weights <- match.arg(weights)
  variance <- match.arg(variance)
  
  if (length(marker1) != length(marker2) || length(marker1) != length(status) ||
      length(marker1) != length(cluster)) {
    stop("marker1, marker2, status, and cluster must have identical lengths.")
  }
  
  # Complete cases only
  ok <- stats::complete.cases(marker1, marker2, status, cluster)
  marker1 <- marker1[ok]
  marker2 <- marker2[ok]
  status <- as.integer(status[ok])
  cluster <- cluster[ok]
  
  if (!all(status %in% c(0L, 1L))) {
    stop("status must contain only 0 (control) and 1 (case) values.")
  }
  
  fit <- estimate_contrast_cov(
    marker1 = marker1, marker2 = marker2, status = status, cluster = cluster,
    delta = delta, fpr_range = fpr_range, weights = weights,
    variance = variance, B = B, n_grid = n_grid
  )
  
  se1 <- sqrt(max(fit$Sigma_hat[1, 1], 1e-12))
  se2 <- sqrt(max(fit$Sigma_hat[2, 2], 1e-12))
  rho12 <- fit$Sigma_hat[1, 2] / (se1 * se2)
  rho12 <- max(min(rho12, 1), -1)
  
  z1 <- abs(fit$delta_vec["d_auc"]) / se1
  z2 <- abs(fit$delta_vec["d_sauc"]) / se2
  z_max <- max(z1, z2)
  
  c_alpha <- biv_max_quantile(rho12, alpha = alpha)
  p_global <- biv_max_pvalue(z_max, rho12)
  
  # Two-stage hierarchical decision rule
  if (z1 > c_alpha) {
    decision <- "Reject H0 at Stage 1 (global/partial AUC difference)"
    reject <- TRUE
    stage_rejected <- 1L
  } else if (z2 > c_alpha) {
    decision <- "Reject H0 at Stage 2 (shifted AUC shape/crossing difference)"
    reject <- TRUE
    stage_rejected <- 2L
  } else {
    decision <- "Fail to reject H0"
    reject <- FALSE
    stage_rejected <- 0L
  }
  
  out <- list(
    auc1 = fit$est1$auc,
    auc2 = fit$est2$auc,
    sauc1 = fit$est1$sauc,
    sauc2 = fit$est2$sauc,
    delta_auc = as.numeric(fit$delta_vec["d_auc"]),
    delta_sauc = as.numeric(fit$delta_vec["d_sauc"]),
    se_auc = se1,
    se_sauc = se2,
    cov_matrix = fit$Sigma_hat,
    rho12 = rho12,
    z1 = as.numeric(z1),
    z2 = as.numeric(z2),
    z_max = as.numeric(z_max),
    c_alpha = c_alpha,
    p_value = p_global,
    reject = reject,
    stage_rejected = stage_rejected,
    decision = decision,
    roc1 = fit$est1$roc,
    roc2 = fit$est2$roc,
    t_grid = fit$est1$t_grid,
    params = list(
      delta = delta,
      fpr_range = fpr_range,
      weights = weights,
      variance = variance,
      alpha = alpha,
      n0 = fit$n0,
      n1 = fit$n1,
      N0 = sum(status == 0L),
      N1 = sum(status == 1L)
    )
  )
  class(out) <- "clusteredSAUC"
  out
}

#' Multi-Region Partial Shifted AUC Comparison with Holm-Bonferroni Adjustment
#'
#' Evaluates the calibrated two-stage test across multiple pre-specified false
#' positive rate intervals \eqn{\mathcal{I}_1, \dots, \mathcal{I}_L} and applies
#' Holm-Bonferroni step-down multiplicity correction across regions.
#'
#' @param marker1 Numeric vector of measurements for biomarker 1.
#' @param marker2 Numeric vector of measurements for biomarker 2.
#' @param status Binary disease status vector (0 = control, 1 = case).
#' @param cluster Vector of subject or cluster identifiers.
#' @param intervals List of numeric vectors of length 2 specifying FPR sub-intervals.
#' @param delta Vertical shift parameter in (-1, 1). Default is 0.25.
#' @param weights Weighting scheme: \code{"subject"} or \code{"observation"}.
#' @param variance Variance method: \code{"analytic"} or \code{"bootstrap"}.
#' @param alpha Nominal family-wise significance level across all intervals. Default is 0.05.
#' @param B Number of bootstrap replicates if \code{variance = "bootstrap"}.
#' @param n_grid Number of quadrature grid points per interval.
#'
#' @return A data.frame summarizing regional contrasts, test statistics, raw p-values,
#'   and Holm-adjusted p-values, with individual \code{"clusteredSAUC"} fits attached as
#'   an attribute \code{"fits"}.
#' @export
clustered_psauc_regions <- function(marker1, marker2, status, cluster,
                                    intervals = list(c(0, 0.20), c(0.20, 0.50)),
                                    delta = 0.25,
                                    weights = c("subject", "observation"),
                                    variance = c("analytic", "bootstrap"),
                                    alpha = 0.05,
                                    B = 500L,
                                    n_grid = 2000L) {
  weights <- match.arg(weights)
  variance <- match.arg(variance)
  
  fits <- lapply(intervals, function(iv) {
    clustered_sauc_test(
      marker1 = marker1, marker2 = marker2, status = status, cluster = cluster,
      delta = delta, fpr_range = iv, weights = weights, variance = variance,
      alpha = alpha, B = B, n_grid = n_grid
    )
  })
  
  raw_p <- vapply(fits, function(f) f$p_value, numeric(1))
  adj_p <- stats::p.adjust(raw_p, method = "holm")
  
  res <- data.frame(
    interval = vapply(intervals, function(iv) sprintf("[%.2f, %.2f]", iv[1], iv[2]), character(1)),
    pauc1 = vapply(fits, function(f) f$auc1, numeric(1)),
    pauc2 = vapply(fits, function(f) f$auc2, numeric(1)),
    delta_pauc = vapply(fits, function(f) f$delta_auc, numeric(1)),
    se_pauc = vapply(fits, function(f) f$se_auc, numeric(1)),
    psauc1 = vapply(fits, function(f) f$sauc1, numeric(1)),
    psauc2 = vapply(fits, function(f) f$sauc2, numeric(1)),
    delta_psauc = vapply(fits, function(f) f$delta_sauc, numeric(1)),
    se_psauc = vapply(fits, function(f) f$se_sauc, numeric(1)),
    z_pauc = vapply(fits, function(f) f$z1, numeric(1)),
    z_psauc = vapply(fits, function(f) f$z2, numeric(1)),
    p_raw = raw_p,
    p_holm = adj_p,
    reject_holm = adj_p < alpha,
    stringsAsFactors = FALSE
  )
  attr(res, "fits") <- fits
  res
}