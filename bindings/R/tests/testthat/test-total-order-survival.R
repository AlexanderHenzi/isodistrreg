survival_threshold <- survival_isotonic_distributional_regression_threshold
plain_survival <- plain_survival_isotonic_distributional_regression
plain_survival_threshold <-
  plain_survival_isotonic_distributional_regression_threshold

test_that("survival functions reject event indicators other than 0 and 1", {
  x <- c(1, 2, 3, 4)
  y <- c(2, 1, 4, 3)
  w <- rep(1, 4)
  invalid <- list(
    c(1L, NA, 1L, 1L),
    c(2L, 1L, 2L, 2L), # status coding with 1 = censored, 2 = event
    factor(c("dead", "alive", "dead", "dead")),
    factor(rep("alive", 4), levels = c("alive", "dead")), # codes all 1
    c(1L, -1L, 1L, 1L)
  )
  for (y_observed in invalid) {
    expect_error(survival_threshold(2.5, x, y, y_observed, w), "'y_observed'")
    expect_error(plain_survival(x, y, y_observed, w), "'y_observed'")
    expect_error(
      plain_survival_threshold(2.5, x, y, y_observed, w),
      "'y_observed'"
    )
  }
})

test_that("survival threshold functions reject a NaN threshold", {
  x <- c(1, 2, 3, 4)
  y <- c(2, 1, 4, 3)
  y_observed <- rep(1L, 4)
  w <- rep(1, 4)
  expect_error(survival_threshold(NaN, x, y, y_observed, w), "'threshold'")
  expect_error(
    plain_survival_threshold(NaN, x, y, y_observed, w),
    "'threshold'"
  )
})
