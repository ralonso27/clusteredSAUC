test_that("Reproduces PBC longitudinal cohort results in Section 8", {
  skip_if_not_installed("survival")
  data("pbcseq", package = "survival")
  
  pbc_clean <- subset(pbcseq, !is.na(bili) & !is.na(ast))
  status <- as.integer(pbc_clean$status %in% c(1, 2))
  
  fit_subj <- clustered_sauc_test(
    marker1 = pbc_clean$bili,
    marker2 = pbc_clean$ast,
    status = status,
    cluster = pbc_clean$id,
    delta = 0.25,
    weights = "subject",
    variance = "analytic"
  )
  
  expect_equal(round(fit_subj$auc1, 4), 0.8370)
  expect_equal(round(fit_subj$auc2, 4), 0.7187)
  expect_equal(round(fit_subj$delta_auc, 4), 0.1184)
  expect_equal(round(fit_subj$sauc1, 4), 0.9540)
  expect_equal(round(fit_subj$sauc2, 4), 0.8744)
  expect_equal(round(fit_subj$delta_sauc, 4), 0.0795)
  expect_true(fit_subj$p_value < 1e-4)
  
  # Regional specificity intervals
  reg <- clustered_psauc_regions(
    marker1 = pbc_clean$bili,
    marker2 = pbc_clean$ast,
    status = status,
    cluster = pbc_clean$id,
    intervals = list(c(0, 0.20), c(0.20, 0.50)),
    delta = 0.25,
    weights = "subject"
  )
  expect_equal(round(reg$delta_pauc[1], 4), 0.0528)
  expect_equal(round(reg$delta_psauc[1], 4), 0.0528)
  expect_equal(round(reg$delta_pauc[2], 4), 0.0486)
  expect_equal(round(reg$delta_psauc[2], 4), 0.0268)
})