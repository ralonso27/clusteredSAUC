#' @export
print.clusteredSAUC <- function(x, digits = 4L, ...) {
  p <- x$params
  is_partial <- !(p$fpr_range[1] == 0 && p$fpr_range[2] == 1)
  idx_name <- if (is_partial) "pAUC" else "AUC"
  sidx_name <- if (is_partial) "psAUC" else "sAUC"
  
  cat("\nCalibrated Two-Stage Clustered", sidx_name, "Test\n")
  cat(sprintf("Clusters: n0 = %d (N0 = %d obs), n1 = %d (N1 = %d obs)\n",
              p$n0, p$N0, p$n1, p$N1))
  cat(sprintf("Settings: weights = '%s', variance = '%s', delta = %.2f, FPR = [%.2f, %.2f]\n\n",
              p$weights, p$variance, p$delta, p$fpr_range[1], p$fpr_range[2]))
  
  tab <- data.frame(
    Stage = c(paste0("Stage 1 (", idx_name, ")"), paste0("Stage 2 (", sidx_name, ")")),
    Marker1 = round(c(x$auc1, x$sauc1), digits),
    Marker2 = round(c(x$auc2, x$sauc2), digits),
    Diff = round(c(x$delta_auc, x$delta_sauc), digits),
    SE = round(c(x$se_auc, x$se_sauc), digits),
    Z = round(c(x$z1, x$z2), 3L)
  )
  print(tab, row.names = FALSE)
  
  cat(sprintf("\nJoint calibration: rho12 = %.3f, c_alpha(%.2f) = %.3f, Z_max = %.3f, p = %.4g\n",
              x$rho12, p$alpha, x$c_alpha, x$z_max, x$p_value))
  cat("Decision:", x$decision, "\n\n")
  invisible(x)
}

#' @export
summary.clusteredSAUC <- function(object, ...) {
  print(object, ...)
  cat("Estimated Asymptotic Covariance Matrix:\n")
  print(object$cov_matrix)
  invisible(object)
}

#' Plot Clustered Empirical ROC or Vertically Shifted ROC Curves
#'
#' @param x An object of class \code{"clusteredSAUC"}.
#' @param shifted Logical; if \code{TRUE}, plots \eqn{\tau_\delta(\widehat{\mathrm{ROC}}_k(t))}.
#' @param col Vector of two colors for Biomarker 1 and Biomarker 2.
#' @param lwd Line width. Default is 2.
#' @param ... Additional graphical parameters passed to \code{plot()}.
#' @export
plot.clusteredSAUC <- function(x, shifted = FALSE,
                               col = c("#1f4e78", "#b22222"),
                               lwd = 2, ...) {
  t_g <- x$t_grid
  delta <- x$params$delta
  if (shifted) {
    y1 <- pmax(0, pmin(1, x$roc1 + delta))
    y2 <- pmax(0, pmin(1, x$roc2 + delta))
    ylab <- sprintf("Shifted Sensitivity (delta = %.2f)", delta)
    main <- "Clustered Shifted ROC Curves"
  } else {
    y1 <- x$roc1
    y2 <- x$roc2
    ylab <- "True Positive Rate (Sensitivity)"
    main <- "Clustered Empirical ROC Curves"
  }
  
  graphics::plot(t_g, y1, type = "s", col = col[1], lwd = lwd,
                 xlim = c(0, 1), ylim = c(0, 1),
                 xlab = "False Positive Rate (1 - Specificity)",
                 ylab = ylab, main = main, ...)
  graphics::lines(t_g, y2, type = "s", col = col[2], lwd = lwd, lty = 2)
  if (!shifted) {
    graphics::abline(0, 1, lty = 3, col = "gray60")
  }
  graphics::legend("bottomright",
                   legend = c(sprintf("Marker 1 (AUC=%.3f, sAUC=%.3f)", x$auc1, x$sauc1),
                              sprintf("Marker 2 (AUC=%.3f, sAUC=%.3f)", x$auc2, x$sauc2)),
                   col = col, lwd = lwd, lty = c(1, 2), bty = "n")
  invisible(x)
}