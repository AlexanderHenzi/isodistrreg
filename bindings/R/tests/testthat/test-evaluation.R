test_that("cdf.data.frame computes empirical CDF at thresholds", {
  predictions <- data.frame(a = c(1, 3), b = c(2, 4), c = c(3, 5))
  result <- cdf(predictions, thresholds = c(0, 2, 3, 6))

  # Row 1: values {1, 2, 3}. ecdf: P(X <= 0) = 0, P(X <= 2) = 2/3,
  #   P(X <= 3) = 1, P(X <= 6) = 1
  # Row 2: values {3, 4, 5}. ecdf: P(X <= 0) = 0, P(X <= 2) = 0,
  #   P(X <= 3) = 1/3, P(X <= 6) = 1
  expected <- matrix(
    c(
      0, 2 / 3, 1, 1,
      0, 0, 1 / 3, 1
    ),
    nrow = 2,
    ncol = 4,
    byrow = TRUE
  )
  expect_equal(result, expected)
})

test_that("qpred.data.frame computes empirical quantiles", {
  predictions <- data.frame(a = c(1, 10), b = c(2, 20), c = c(3, 30))
  result <- qpred(predictions, quantiles = c(0, 0.5, 1))

  # stats::quantile type 1 (inverse of ecdf):
  # Row 1: values {1, 2, 3}. Q(0) = 1, Q(0.5) = 2, Q(1) = 3
  # Row 2: values {10, 20, 30}. Q(0) = 10, Q(0.5) = 20, Q(1) = 30
  expected <- matrix(
    c(
      1, 2, 3,
      10, 20, 30
    ),
    nrow = 2,
    ncol = 3,
    byrow = TRUE
  )
  expect_equal(result, expected)
})

test_that("crps is infinite for predictive CDFs that end below 1", {
  fit <- idr(
    c(1, 2, 3, 4), data.frame(x = 1:4), c(TRUE, TRUE, FALSE, FALSE),
    progress = FALSE
  )
  pred <- predict(fit)
  expect_equal(pred$cdf[, ncol(pred$cdf)], c(1, 1, 0, 0))
  # Rows whose CDF reaches 1 keep their finite score.
  expect_equal(crps(pred, c(1, 1, 4, 1000)), c(0, 1, Inf, Inf))
  expect_equal(crps(pred, c(NA, 1, NA, 4)), c(NA, 1, NA, Inf))

  # A grid that stops below the largest response cuts off probability mass.
  bag <- function(grid) {
    idrbag(
      c(1, 3, 2, 5, 4), data.frame(x = 1:5), newdata = data.frame(x = c(2, 4)),
      b = 20, p = 0.6, seed = 1, grid = grid, progress = FALSE
    )
  }
  expect_equal(crps(bag(c(1, 2)), c(2, 3)), c(Inf, Inf))
  expect_true(all(is.finite(crps(bag(1:5), c(2, 3)))))
})

test_that("crps is infinite for predictions without jump points", {
  pred <- structure(
    list(points = numeric(0), cdf = matrix(numeric(0), nrow = 2, ncol = 0)),
    class = "idr"
  )
  expect_equal(crps(pred, 1), c(Inf, Inf))
  expect_equal(crps(pred, c(NA, 1)), c(NA, Inf))
})

test_that("crps handles infinite observations and grid points", {
  y <- c(2, 1, 4, 3)
  X <- data.frame(x = as.double(1:4))
  pred <- predict(idr(y, X, progress = FALSE))
  expect_equal(crps(pred, c(Inf, -Inf, Inf, -Inf)), rep(Inf, 4))

  bag <- function(grid) {
    idrbag(y, X, b = 3, p = 0.5, seed = 1, grid = grid, progress = FALSE)
  }
  expect_equal(crps(bag(c(-Inf, 1:4, Inf)), 2), crps(bag(1:4), 2))
})

test_that("plot passes do.points on to plot.stepfun", {
  pred <- predict(
    idr(c(2, 1, 4, 3), data.frame(x = as.double(1:4)), progress = FALSE)
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(pred))
  expect_silent(plot(pred, do.points = TRUE, pch = 3))
})

test_that("crps and pit return numeric(0) for data frames without rows", {
  empty <- data.frame(a = 1, b = 2)[0, ]
  expect_identical(crps(empty, numeric(0)), numeric(0))
  expect_identical(crps(empty, 1), numeric(0))
  expect_identical(pit(empty, numeric(0)), numeric(0))
  expect_identical(pit(empty, numeric(0), randomize = FALSE), numeric(0))
})

test_that("crps of integer forecasts does not overflow", {
  predictions <- data.frame(a = 2000000000L)
  expect_silent(score <- crps(predictions, -2000000000L))
  expect_equal(score, 4e9)
})

test_that("pit.data.frame returns NA for missing observations", {
  predictions <- data.frame(a = c(1, 5, 5), b = c(2, 6, 6))
  y <- c(NA, 5, 7)
  expect_equal(pit(predictions, y, randomize = FALSE), c(NA, 0.5, 1))

  randomized <- pit(predictions, y, seed = 1)
  expect_equal(randomized[c(1, 3)], c(NA, 1))
  expect_true(randomized[2] > 0 && randomized[2] < 0.5)
  # No observation at a jump of its predictive CDF.
  expect_equal(pit(predictions, c(NA, 7, 0)), c(NA, 1, 0))
})

test_that("qscore is defined at the levels 0 and 1 for infinite quantiles", {
  fit <- idr(
    c(1, 2, 3, 4), data.frame(x = 1:4), c(TRUE, TRUE, FALSE, FALSE),
    progress = FALSE
  )
  pred <- predict(fit)
  # The last two CDFs end at 0, so their quantiles are infinite.
  expect_equal(qpred(pred, 1)[, 1], c(1, 2, Inf, Inf))
  expect_equal(qscore(pred, 1, c(1, 3, 3, 4))[, 1], c(0, 2, 0, 0))
  expect_equal(qscore(pred, 0.5, c(1, 3, 3, 4))[, 1], c(0, 1, Inf, Inf))
  expect_equal(qscore(pred, 1, c(NA, 3, NA, 4))[, 1], c(NA, 2, NA, 0))
})
