#' Symmetric Weighted Empirical CDF Evaluation (Handles Ties)
#' @keywords internal
weighted_ecdf_sym <- function(vals, w, eval_points) {
  ord <- order(vals)
  vs <- vals[ord]
  ws <- w[ord]
  uvals <- unique(vs)
  w_grp <- as.numeric(tapply(ws, match(vs, uvals), sum))
  cw_right <- cumsum(w_grp)
  cw_left <- c(0, cw_right[-length(cw_right)])
  
  idx_r <- findInterval(eval_points, uvals, left.open = FALSE)
  idx_l <- findInterval(eval_points, uvals, left.open = TRUE)
  
  f_r <- ifelse(idx_r == 0L, 0, cw_right[idx_r])
  f_l <- ifelse(idx_l == 0L, 0, cw_right[idx_l])
  0.5 * (f_r + f_l)
}

#' Compute Subject-Level Influence Components (Kernel-Free Change-of-Variable Formulation)
#' @keywords internal
compute_influence_components <- function(marker, status, cluster, delta = 0.25,
                                         fpr_range = c(0, 1),
                                         weights = c("subject", "observation"),
                                         n_grid = 2000L) {
  w_info <- compute_cluster_weights(cluster, status, weights = weights)
  x0 <- marker[w_info$idx0]
  y1 <- marker[w_info$idx1]
  w0 <- w_info$w0
  w1 <- w_info$w1
  n0 <- w_info$n0
  n1 <- w_info$n1
  
  t1 <- fpr_range[1]
  t2 <- fpr_range[2]
  width <- t2 - t1
  is_full_domain <- (t1 == 0 && t2 == 1)
  
  est <- clustered_sauc(marker, status, cluster, delta = delta,
                        fpr_range = fpr_range, weights = weights, n_grid = n_grid)
  t_grid <- est$t_grid
  trap_w <- est$trap_w
  roc_t <- est$roc
  xi_t <- est$xi
  
  # Active untruncated indicator I(0 < ROC(t) + delta < 1)
  active_ind <- as.numeric((roc_t + delta > 0) & (roc_t + delta < 1))
  
  # ----------------------------------------------------------------------------
  # 1. Case-subject influence components V1 and S1 (integral over t in [t1, t2])
  # ----------------------------------------------------------------------------
  ind1 <- outer(y1, xi_t, "<=") - matrix(1 - roc_t, nrow = length(y1), ncol = length(t_grid), byrow = TRUE)
  
  if (is_full_domain) {
    diff_mat <- outer(y1, x0, "-")
    psi_mat <- (diff_mat > 0) + 0.5 * (diff_mat == 0)
    v1_obs <- as.numeric(psi_mat %*% w0) - est$auc
  } else {
    v1_obs <- -as.numeric(ind1 %*% trap_w) / width
  }
  s1_obs <- -as.numeric(ind1 %*% (trap_w * active_ind)) / width
  
  # ----------------------------------------------------------------------------
  # 2. Control-subject influence components V0 and S0 (KERNEL-FREE via dG_hat(c))
  #    Change of variable c = F^{-1}(1 - t), dt = -f(c) dc
  # ----------------------------------------------------------------------------
  if (is_full_domain) {
    v0_obs <- as.numeric(t(w1) %*% psi_mat) - est$auc
    c_in_range <- rep(TRUE, length(y1))
  } else {
    # Threshold bounds [xi_{t2}, xi_{t1}] corresponding to FPR in [t1, t2]
    c_low <- xi_t[length(xi_t)]
    c_high <- xi_t[1L]
    c_in_range <- (y1 >= c_low) & (y1 <= c_high)
  }
  
  y_sub <- y1[c_in_range]
  w1_sub <- w1[c_in_range]
  
  if (length(y_sub) > 0L) {
    G_at_y <- weighted_ecdf_sym(y1, w1, y_sub)
    F_at_y <- weighted_ecdf_sym(x0, w0, y_sub)
    roc_at_y <- 1 - G_at_y
    act_y <- as.numeric((roc_at_y + delta > 0) & (roc_at_y + delta < 1))
    
    # Symmetric tie-consistent indicator I(X <= Y) - F_hat(Y)
    diff_xy <- outer(x0, y_sub, "-")
    ind_x_le_y <- (diff_xy < 0) + 0.5 * (diff_xy == 0)
    kernel_xy <- sweep(ind_x_le_y, 2L, F_at_y, "-")
    
    if (!is_full_domain) {
      v0_obs <- as.numeric(kernel_xy %*% w1_sub) / width
    }
    s0_obs <- as.numeric(kernel_xy %*% (w1_sub * act_y)) / width
  } else {
    if (!is_full_domain) {
      v0_obs <- numeric(length(x0))
    }
    s0_obs <- numeric(length(x0))
  }
  
  # ----------------------------------------------------------------------------
  # 3. Aggregate to subject-level influence vectors: n_g * sum_r w_{g,ir} * (...)
  # ----------------------------------------------------------------------------
  cl0_f <- factor(w_info$cl0, levels = names(w_info$m0))
  cl1_f <- factor(w_info$cl1, levels = names(w_info$m1))
  
  V0 <- n0 * as.numeric(tapply(w0 * v0_obs, cl0_f, sum))
  S0 <- n0 * as.numeric(tapply(w0 * s0_obs, cl0_f, sum))
  
  V1 <- n1 * as.numeric(tapply(w1 * v1_obs, cl1_f, sum))
  S1 <- n1 * as.numeric(tapply(w1 * s1_obs, cl1_f, sum))
  
  list(
    est = est,
    V0 = V0, S0 = S0,
    V1 = V1, S1 = S1,
    n0 = n0, n1 = n1
  )
}

#' Estimate Covariance Matrix of Paired Contrasts (Analytic or Cluster Bootstrap)
#' @keywords internal
estimate_contrast_cov <- function(marker1, marker2, status, cluster,
                                  delta = 0.25, fpr_range = c(0, 1),
                                  weights = c("subject", "observation"),
                                  variance = c("analytic", "bootstrap"),
                                  B = 500L, n_grid = 2000L) {
  variance <- match.arg(variance)
  weights <- match.arg(weights)
  
  inf1 <- compute_influence_components(marker1, status, cluster, delta = delta,
                                       fpr_range = fpr_range, weights = weights, n_grid = n_grid)
  inf2 <- compute_influence_components(marker2, status, cluster, delta = delta,
                                       fpr_range = fpr_range, weights = weights, n_grid = n_grid)
  
  delta_vec <- c(
    d_auc = inf1$est$auc - inf2$est$auc,
    d_sauc = inf1$est$sauc - inf2$est$sauc
  )
  
  if (variance == "analytic") {
    U0 <- cbind(inf1$V0 - inf2$V0, inf1$S0 - inf2$S0)
    U1 <- cbind(inf1$V1 - inf2$V1, inf1$S1 - inf2$S1)
    n0 <- inf1$n0
    n1 <- inf1$n1
    
    Sigma_hat <- (t(U0) %*% U0) / (n0 * (n0 - 1)) + (t(U1) %*% U1) / (n1 * (n1 - 1))
  } else {
    # Stratified subject-level cluster bootstrap
    w_info <- compute_cluster_weights(cluster, status, weights = weights)
    cl0_ids <- names(w_info$m0)
    cl1_ids <- names(w_info$m1)
    n0 <- length(cl0_ids)
    n1 <- length(cl1_ids)
    
    idx_by_cl0 <- split(w_info$idx0, w_info$cl0)
    idx_by_cl1 <- split(w_info$idx1, w_info$cl1)
    
    boot_mat <- matrix(NA_real_, nrow = B, ncol = 2L)
    for (b in seq_len(B)) {
      samp0 <- sample(cl0_ids, size = n0, replace = TRUE)
      samp1 <- sample(cl1_ids, size = n1, replace = TRUE)
      
      rows0 <- unlist(idx_by_cl0[samp0], use.names = FALSE)
      rows1 <- unlist(idx_by_cl1[samp1], use.names = FALSE)
      
      new_cl0 <- rep(paste0("C0_", seq_len(n0)), times = lengths(idx_by_cl0[samp0]))
      new_cl1 <- rep(paste0("C1_", seq_len(n1)), times = lengths(idx_by_cl1[samp1]))
      
      b_idx <- c(rows0, rows1)
      b_status <- c(rep(0L, length(rows0)), rep(1L, length(rows1)))
      b_cluster <- c(new_cl0, new_cl1)
      
      e1 <- clustered_sauc(marker1[b_idx], b_status, b_cluster, delta = delta,
                           fpr_range = fpr_range, weights = weights, n_grid = n_grid)
      e2 <- clustered_sauc(marker2[b_idx], b_status, b_cluster, delta = delta,
                           fpr_range = fpr_range, weights = weights, n_grid = n_grid)
      
      boot_mat[b, ] <- c(e1$auc - e2$auc, e1$sauc - e2$sauc)
    }
    Sigma_hat <- stats::cov(boot_mat)
  }
  
  dimnames(Sigma_hat) <- list(c("d_auc", "d_sauc"), c("d_auc", "d_sauc"))
  
  list(
    est1 = inf1$est,
    est2 = inf2$est,
    delta_vec = delta_vec,
    Sigma_hat = Sigma_hat,
    n0 = inf1$n0,
    n1 = inf1$n1
  )
}