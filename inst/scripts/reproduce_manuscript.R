# ==============================================================================
# Reproducible Scripts for:
# "Comparison of Paired ROC Curves under Clustered Data via a Calibrated
#  Two-Stage Shifted AUC Procedure"
# ==============================================================================

library(clusteredSAUC)
library(survival)

# ------------------------------------------------------------------------------
# 1. Clinical Application: Mayo Clinic PBC Cohort (Section 8, Table 3)
# ------------------------------------------------------------------------------
data(pbcseq, package = "survival")

# Informative cluster size correlation across full cohort (N = 312)
visits_per_id <- as.numeric(table(pbcseq$id))
mean_bili     <- tapply(pbcseq$bili, pbcseq$id, mean, na.rm = TRUE)
mean_alb      <- tapply(pbcseq$albumin, pbcseq$id, mean, na.rm = TRUE)

cat("Full cohort Spearman r (visits vs bilirubin):",
    cor(visits_per_id, mean_bili, method = "spearman"), "\n")
cat("Full cohort Spearman r (visits vs albumin):",
    cor(visits_per_id, mean_alb, method = "spearman"), "\n")

# Advanced cirrhosis subcohort (stage == 4, N = 211 patients, 972 visits)
pbc4 <- subset(pbcseq, stage == 4)
pbc4$event       <- as.integer(pbc4$status == 2)
pbc4$neg_albumin <- -pbc4$albumin

# Primary Analysis: Subject-Level Weighting (Analytic & Bootstrap)
res_subj_ana <- clustered_sauc_test(
  marker1 = pbc4$neg_albumin, marker2 = pbc4$protime,
  status = pbc4$event, cluster = pbc4$id,
  delta = 0.25, weighting = "subject", variance = "analytic"
)
res_subj_boot <- clustered_sauc_test(
  marker1 = pbc4$neg_albumin, marker2 = pbc4$protime,
  status = pbc4$event, cluster = pbc4$id,
  delta = 0.25, weighting = "subject", variance = "bootstrap",
  B = 1000, seed = 2026
)

# Sensitivity Analysis: Observation-Level Weighting
res_obs_ana <- clustered_sauc_test(
  marker1 = pbc4$neg_albumin, marker2 = pbc4$protime,
  status = pbc4$event, cluster = pbc4$id,
  delta = 0.25, weighting = "observation", variance = "analytic"
)

print(res_subj_ana)
print(res_subj_boot)
print(res_obs_ana)

# ------------------------------------------------------------------------------
# 2. Monte Carlo Simulation Generator (Section 7, Equation 32)
# ------------------------------------------------------------------------------
simulate_clustered_paired <- function(n_g = 50, rho_intra = 0.3, rho_mark = 0.6,
                                      mu1 = c(0.953, 1.350),
                                      sd1 = c(1.000, 1.732),
                                      lambda_m = 4) {
  R_mark <- matrix(c(1, rho_mark, rho_mark, 1), 2, 2)
  L <- chol(R_mark)

  gen_group <- function(n, mu, sd, status_val, id_offset) {
    m_vec <- 1L + rpois(n, lambda = lambda_m)
    out <- vector("list", n)
    for (i in seq_len(n)) {
      m <- m_vec[i]
      u <- as.numeric(rnorm(2) %*% L)
      eps <- matrix(rnorm(m * 2), m, 2) %*% L
      x1 <- mu[1] + sd[1] * (sqrt(rho_intra) * u[1] + sqrt(1 - rho_intra) * eps[, 1])
      x2 <- mu[2] + sd[2] * (sqrt(rho_intra) * u[2] + sqrt(1 - rho_intra) * eps[, 2])
      out[[i]] <- data.frame(
        id = id_offset + i, status = status_val, marker1 = x1, marker2 = x2
      )
    }
    do.call(rbind, out)
  }

  rbind(
    gen_group(n_g, c(0, 0), c(1, 1), 0L, 0L),
    gen_group(n_g, mu1, sd1, 1L, n_g)
  )
}

set.seed(123)
sim_dat <- simulate_clustered_paired(n_g = 50, rho_intra = 0.3)
print(clustered_sauc_test(sim_dat$marker1, sim_dat$marker2,
                          sim_dat$status, sim_dat$id, delta = 0.25))