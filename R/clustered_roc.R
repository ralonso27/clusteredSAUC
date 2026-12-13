#' Compute Normalized Cluster Weights
#'
#' @param cluster Vector of cluster/subject identifiers.
#' @param status Binary disease status vector (0 = control, 1 = case).
#' @param weights Character string: \code{"subject"} for cluster-balanced weights
#'   \eqn{(n_g m_{gi})^{-1}} or \code{"observation"} for equal observation weights \eqn{N_g^{-1}}.
#'
#' @return A list with indices and normalized weights for controls (0) and cases (1).
#' @keywords internal
compute_cluster_weights <- function(cluster, status, weights = c("subject", "observation")) {
  weights <- match.arg(weights)
  idx0 <- which(status == 0L)
  idx1 <- which(status == 1L)
  
  if (length(idx0) == 0L || length(idx1) == 0L) {
    stop("Both control (0) and case (1) observations must be present.")
  }
  
  cl0 <- as.character(cluster[idx0])
  cl1 <- as.character(cluster[idx1])
  
  # Ensure clusters do not cross disease status
  if (length(intersect(unique(cl0), unique(cl1))) > 0L) {
    stop("Each cluster/subject must belong exclusively to status 0 or status 1.")
  }
  
  m0_tab <- table(cl0)
  m1_tab <- table(cl1)
  n0 <- length(m0_tab)
  n1 <- length(m1_tab)
  N0 <- length(idx0)
  N1 <- length(idx1)
  
  if (weights == "subject") {
    w0 <- 1 / (n0 * as.numeric(m0_tab[cl0]))
    w1 <- 1 / (n1 * as.numeric(m1_tab[cl1]))
  } else {
    w0 <- rep(1 / N0, N0)
    w1 <- rep(1 / N1, N1)
  }
  
  list(
    idx0 = idx0, idx1 = idx1,
    cl0 = cl0, cl1 = cl1,
    n0 = n0, n1 = n1,
    N0 = N0, N1 = N1,
    w0 = w0, w1 = w1,
    m0 = m0_tab, m1 = m1_tab
  )
}

#' Evaluate Weighted Empirical CDF and Quantiles
#' @keywords internal
weighted_ecdf_eval <- function(x, w, grid_x) {
  ord <- order(x)
  xs <- x[ord]
  ws <- w[ord]
  # Collapse ties
  ux <- unique(xs)
  cw <- cumsum(tapply(ws, match(xs, ux), sum))
  idx <- findInterval(grid_x, ux)
  res <- numeric(length(grid_x))
  pos <- idx > 0L
  res[pos] <- cw[idx[pos]]
  res
}

#' Evaluate Clustered Empirical ROC Curve on a Grid
#' @keywords internal
eval_clustered_roc <- function(x0, w0, y1, w1, t_grid) {
  # Weighted quantile F^{-1}(1 - t)
  ord0 <- order(x0)
  x0s <- x0[ord0]
  w0s <- w0[ord0]
  ux0 <- unique(x0s)
  cw0 <- cumsum(tapply(w0s, match(x0s, ux0), sum))
  
  u <- 1 - t_grid
  # Generalized inverse: inf {c : F(c) >= u}
  q_idx <- findInterval(u, cw0, left.open = TRUE) + 1L
  q_idx <- pmin(pmax(q_idx, 1L), length(ux0))
  xi_t <- ux0[q_idx]
  xi_t[u <= 0] <- -Inf
  xi_t[u > 1] <- Inf
  
  G_xi <- weighted_ecdf_eval(y1, w1, xi_t)
  roc_t <- 1 - G_xi
  roc_t[t_grid <= 0] <- 0
  roc_t[t_grid >= 1] <- 1
  list(roc = roc_t, xi = xi_t)
}

#' Compute Clustered AUC, sAUC, pAUC, and psAUC
#'
#' @param marker Numeric vector of biomarker measurements.
#' @param status Binary disease indicator (0 = control, 1 = case).
#' @param cluster Vector of subject/cluster identifiers.
#' @param delta Vertical shift parameter in (-1, 1). Default is 0.25.
#' @param fpr_range Numeric vector of length 2 specifying \eqn{[t_1, t_2] \subseteq [0, 1]}.
#' @param weights Weighting scheme: \code{"subject"} or \code{"observation"}.
#' @param n_grid Number of quadrature grid points over \eqn{[t_1, t_2]}. Default is 2000.
#'
#' @return A list containing \code{pauc}, \code{psauc}, \code{roc_grid}, and \code{t_grid}.
#' @export
clustered_sauc <- function(marker, status, cluster, delta = 0.25,
                           fpr_range = c(0, 1),
                           weights = c("subject", "observation"),
                           n_grid = 2000L) {
  if (delta <= -1 || delta >= 1) stop("delta must lie strictly inside (-1, 1).")
  if (length(fpr_range) != 2L || fpr_range[1] < 0 || fpr_range[2] > 1 || fpr_range[1] >= fpr_range[2]) {
    stop("fpr_range must satisfy 0 <= t1 < t2 <= 1.")
  }
  
  w_info <- compute_cluster_weights(cluster, status, weights = weights)
  x0 <- marker[w_info$idx0]
  y1 <- marker[w_info$idx1]
  
  # Exact Mann-Whitney AUC when fpr_range == c(0, 1)
  if (fpr_range[1] == 0 && fpr_range[2] == 1) {
    # Outer Mann-Whitney kernel psi(x, y)
    diff_mat <- outer(y1, x0, "-")
    psi_mat <- (diff_mat > 0) + 0.5 * (diff_mat == 0)
    auc_val <- as.numeric(t(w_info$w1) %*% psi_mat %*% w_info$w0)
  } else {
    auc_val <- NULL
  }
  
  # Trapezoidal quadrature on fine grid over [t1, t2]
  t_grid <- seq(fpr_range[1], fpr_range[2], length.out = n_grid)
  dt <- (fpr_range[2] - fpr_range[1]) / (n_grid - 1L)
  trap_w <- rep(dt, n_grid)
  trap_w[c(1L, n_grid)] <- 0.5 * dt
  
  roc_obj <- eval_clustered_roc(x0, w_info$w0, y1, w_info$w1, t_grid)
  roc_t <- roc_obj$roc
  
  if (is.null(auc_val)) {
    auc_val <- sum(trap_w * roc_t)
  }
  shifted_t <- pmax(0, pmin(1, roc_t + delta))
  sauc_val <- sum(trap_w * shifted_t)
  
  list(
    auc = auc_val,
    sauc = sauc_val,
    roc = roc_t,
    xi = roc_obj$xi,
    t_grid = t_grid,
    trap_w = trap_w
  )
}