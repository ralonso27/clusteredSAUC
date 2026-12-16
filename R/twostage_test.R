#' Joint Bivariate Normal Critical Value and P-Value for max(|W1|, |W2|)
#' @keywords internal
biv_max_quantile <- function(rho, alpha = 0.05) {
  if (!is.finite(rho)) {
    return(stats::qnorm(1 - alpha / 2))
  }
  rho <- max(min(rho, 1), -1)
  if (abs(rho) >= 1 - 1e-4) {
    return(stats::qnorm(1 - alpha / 2))
  }
  R <- matrix(c(1, rho, rho, 1), nrow = 2L)
  res <- tryCatch(
    mvtnorm::qmvnorm(1 - alpha, tail = "both.tails", sigma = R)$quantile,
    error = function(e) stats::qnorm(1 - alpha / 2)
  )
  as.numeric(res)
}

biv_max_pvalue <- function(z_max, rho) {
  if (!is.finite(z_max)) return(0)
  if (z_max <= 0) return(1)
  if (!is.finite(rho)) {
    return(2 * (1 - stats::pnorm(z_max)))
  }
  rho <- max(min(rho, 1), -1)
  if (abs(rho) >= 1 - 1e-4) {
    return(2 * (1 - stats::pnorm(z_max)))
  }
  R <- matrix(c(1, rho, rho, 1), nrow = 2L)
  prob_in <- tryCatch(
    mvtnorm::pmvnorm(lower = c(-z_max, -z_max), upper = c(z_max, z_max),
                     mean = c(0, 0), sigma = R),
    error = function(e) 2 * stats::pnorm(z_max) - 1
  )
  max(0, min(1, 1 - as.numeric(prob_in)))
}

#' Calibrated Two-Stage Shifted AUC Test for Paired Clustered Data
#'
#' Compares two paired diagnostic biomarkers evaluated on clustered or longitudinal
#' subjects using a calibrated sequential two-stage test based on the area under
#' the ROC curve (AUC) and the vertically shifted AUC (sAUC). Automatically reduces
#' to univariate inference when marginal variances vanish (e.g., under complete
#' truncation in partial specificity regions).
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
  
  var1 <- fit$Sigma_hat[1, 1]
  var2 <- fit$Sigma_hat[2, 2]
  tol_var <- 1e-12
  
  d1 <- as.numeric(fit$delta_vec["d_auc"])
  d2 <- as.numeric(fit$delta_vec["d_sauc"])
  
  # Explicit handling of singular covariances and zero marginal variances
  if (var1 <= tol_var && var2 <= tol_var) {
    # Case 3: Both contrasts have zero variance (e.g., identical degenerate ROC curves)
    se1 <- 0
    se2 <- 0
    rho12 <- NA_real_
    z1 <- if (abs(d1) <= tol_var) 0 else Inf
    z2 <- if (abs(d2) <= tol_var) 0 else Inf
    z_max <- max(z1, z2)
    c_alpha <- stats::qnorm(1 - alpha / 2)
    p_global <- if (z_max == 0) 1 else 0
    
    if (z1 > c_alpha) {
      decision <- "Reject H0 at Stage 1 (degenerate zero-variance contrast)"
      reject <- TRUE
      stage_rejected <- 1L
    } else if (z2 > c_alpha) {
      decision <- "Reject H0 at Stage 2 (degenerate zero-variance contrast)"
      reject <- TRUE
      stage_rejected <- 2L
    } else {
      decision <- "Fail to reject H0 (degenerate zero-variance contrasts)"
      reject <- FALSE
      stage_rejected <- 0L
    }
    
  } else if (var2 <= tol_var) {
    # Case 1: Complete truncation in Stage 2 (psAUC constant, var2 = 0) -> univariate Stage 1 test
    se1 <- sqrt(var1)
    se2 <- 0
    rho12 <- NA_real_
    z1 <- abs(d1) / se1
    z2 <- if (abs(d2) <= tol_var) 0 else Inf
    z_max <- max(z1, z2)
    c_alpha <- stats::qnorm(1 - alpha / 2)
    p_global <- if (!is.finite(z2)) 0 else 2 * (1 - stats::pnorm(z1))
    
    if (z1 > c_alpha) {
      decision <- "Reject H0 at Stage 1 (univariate reduction; zero Stage 2 variance)"
      reject <- TRUE
      stage_rejected <- 1L
    } else if (z2 > c_alpha) {
      decision <- "Reject H0 at Stage 2 (degenerate zero-variance contrast)"
      reject <- TRUE
      stage_rejected <- 2L
    } else {
      decision <- "Fail to reject H0 (univariate reduction; Stage 2 truncated)"
      reject <- FALSE
      stage_rejected <- 0L
    }
    
  } else if (var1 <= tol_var) {
    # Case 2: Perfect separation in Stage 1 (var1 = 0) -> univariate Stage 2 test
    se1 <- 0
    se2 <- sqrt(var2)
    rho12 <- NA_real_
    z1 <- if (abs(d1) <= tol_var) 0 else Inf
    z2 <- abs(d2) / se2
    z_max <- max(z1, z2)
    c_alpha <- stats::qnorm(1 - alpha / 2)
    p_global <- if (!is.finite(z1)) 0 else 2 * (1 - stats::pnorm(z2))
    
    if (z1 > c_alpha) {
      decision <- "Reject H0 at Stage 1 (degenerate zero-variance contrast)"
      reject <- TRUE
      stage_rejected <- 1L
    } else if (z2 > c_alpha) {
      decision <- "Reject H0 at Stage 2 (univariate reduction; zero Stage 1 variance)"
      reject <- TRUE
      stage_rejected <- 2L
    } else {
      decision <- "Fail to reject H0 (univariate reduction; zero Stage 1 variance)"
      reject <- FALSE
      stage_rejected <- 0L
    }
    
  } else {
    # Case 4: Regular bivariate case (var1 > 0 and var2 > 0)
    se1 <- sqrt(var1)
    se2 <- sqrt(var2)
    rho12 <- fit$Sigma_hat[1, 2] / (se1 * se2)
    rho12 <- max(min(rho12, 1), -1)
    
    z1 <- abs(d1) / se1
    z2 <- abs(d2) / se2
    z_max <- max(z1, z2)
    
    c_alpha <- biv_max_quantile(rho12, alpha = alpha)
    p_global <- biv_max_pvalue(z_max, rho12)
    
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
  }
  
  out <- list(
    auc1 = fit$est1$auc,
    auc2 = fit$est2$auc,
    sauc1 = fit$est1$sauc,
    sauc2 = fit$est2$sauc,
    delta_auc = d1,
    delta_sauc = d2,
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

#' Clustered Vertical ROC Supremum (KS-type) Crossing Test via Subject Bootstrap
#'
#' Benchmark test for crossing clustered ROC curves based on the supremum
#' vertical distance between weighted empirical ROC curves, calibrated via
#' centered subject-level cluster bootstrap.
#'
#' @inheritParams clustered_sauc_test
#' @return A list with test statistic \code{stat_ks}, critical value \code{crit_alpha},
#'   and \code{p_value}.
#' @export
clustered_ks_test <- function(marker1, marker2, status, cluster,
                              fpr_range = c(0, 1),
                              weights = c("subject", "observation"),
                              B = 500L,
                              n_grid = 2000L,
                              alpha = 0.05) {
  weights <- match.arg(weights)
  ok <- stats::complete.cases(marker1, marker2, status, cluster)
  marker1 <- marker1[ok]
  marker2 <- marker2[ok]
  status <- as.integer(status[ok])
  cluster <- cluster[ok]
  
  est1 <- clustered_sauc(marker1, status, cluster, delta = 0,
                         fpr_range = fpr_range, weights = weights, n_grid = n_grid)
  est2 <- clustered_sauc(marker2, status, cluster, delta = 0,
                         fpr_range = fpr_range, weights = weights, n_grid = n_grid)
  
  diff_obs <- est1$roc - est2$roc
  stat_obs <- max(abs(diff_obs))
  
  cl0 <- unique(cluster[status == 0L])
  cl1 <- unique(cluster[status == 1L])
  idx_by_cl0 <- split(which(status == 0L), cluster[status == 0L])
  idx_by_cl1 <- split(which(status == 1L), cluster[status == 1L])
  
  boot_stats <- numeric(B)
  for (b in seq_len(B)) {
    s0 <- sample(cl0, length(cl0), replace = TRUE)
    s1 <- sample(cl1, length(cl1), replace = TRUE)
    
    i0 <- unlist(idx_by_cl0[as.character(s0)], use.names = FALSE)
    i1 <- unlist(idx_by_cl1[as.character(s1)], use.names = FALSE)
    c0 <- rep(paste0("0_", seq_along(s0)), lengths(idx_by_cl0[as.character(s0)]))
    c1 <- rep(paste0("1_", seq_along(s1)), lengths(idx_by_cl1[as.character(s1)]))
    
    idx_b <- c(i0, i1)
    cl_b <- c(c0, c1)
    st_b <- status[idx_b]
    
    b1 <- clustered_sauc(marker1[idx_b], st_b, cl_b, delta = 0,
                         fpr_range = fpr_range, weights = weights, n_grid = n_grid)
    b2 <- clustered_sauc(marker2[idx_b], st_b, cl_b, delta = 0,
                         fpr_range = fpr_range, weights = weights, n_grid = n_grid)
    
    diff_b <- (b1$roc - b2$roc) - diff_obs
    boot_stats[b] <- max(abs(diff_b))
  }
  
  p_val <- mean(boot_stats >= stat_obs)
  crit_val <- as.numeric(stats::quantile(boot_stats, probs = 1 - alpha))
  
  list(
    stat_ks = stat_obs,
    crit_alpha = crit_val,
    p_value = p_val,
    reject = (stat_obs > crit_val),
    weights = weights,
    B = B
  )
}