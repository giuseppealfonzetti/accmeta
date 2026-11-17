th5 <- c(1.2, -2.3, -0.7, 0.3, 0.2)

biv_fit <- function() {
  set.seed(1)
  x <- sim_data(12, th5, rep(100, 12), N1 = rep(40, 12))
  d <- set_meta_data(x, CC = 0.5, DESIGN = rep("case-control", 12))
  fit_meta_model(d, MODEL = "bivariate", ESTIMATOR = "lmm")
}

test_that("sroc curve passes through the mean and regions nest", {
  f <- biv_fit()
  s <- sroc(f)
  at <- stats::approx(s$CURVE$fpr, s$CURVE$se, s$MEAN["fpr"])$y
  expect_equal(unname(at), unname(s$MEAN["se"]), tolerance = 1e-3)
  expect_setequal(levels(droplevels(s$REGIONS$region)), c("confidence", "prediction", "random"))
  ci <- s$REGIONS[s$REGIONS$region == "confidence", ]
  pr <- s$REGIONS[s$REGIONS$region == "prediction", ]
  expect_true(all(range(ci$se) >= min(pr$se) & range(ci$se) <= max(pr$se)))
  expect_equal(s$STUDIES$fpr, unname(f$DATA$tab[, "n10"] / rowSums(f$DATA$tab[, c("n10", "n00")])))
})

test_that("sroc drops the random region for a singular Sigma", {
  f <- biv_fit()
  f$THETA[5] <- -30
  s <- sroc(f)
  expect_false("random" %in% s$REGIONS$region)
})

test_that("plot draws the sroc and returns the fit", {
  f <- biv_fit()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  out <- withVisible(plot(f))
  expect_false(out$visible)
  expect_identical(out$value, f)
})
