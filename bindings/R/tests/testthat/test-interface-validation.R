test_that("crps works for fits with few jump points and recycles scalar y", {
  fit <- idr(c(0, 0, 1, 1), data.frame(x = rep(1, 4)), progress = FALSE)
  pred <- predict(fit, data.frame(x = 1:2))
  # Two jump points, two predictions: used to fail with "subscript out of
  # bounds".
  expect_equal(crps(pred, c(0, 1)), c(0.25, 0.25))

  fit5 <- idr(as.double(1:5), data.frame(x = as.double(1:5)), progress = FALSE)
  pred5 <- predict(fit5, data.frame(x = 1:5))
  # Scalar y must be recycled to all predictions, not score only the first.
  expect_equal(crps(pred5, 3), c(2, 1, 0, 1, 2))

  fit1 <- idr(rep(1, 3), data.frame(x = as.double(1:3)), progress = FALSE)
  pred1 <- predict(fit1, data.frame(x = 1:3))
  expect_length(crps(pred1, c(1, 1, 1)), 3)
})

test_that("ordered factor covariates are converted by level, not by label", {
  X <- data.frame(f = factor(c("lo", "mid", "hi", "hi"),
    levels = c("lo", "mid", "hi"), ordered = TRUE
  ))
  fit <- idr(c(1, 2, 3, 3), X, progress = FALSE)
  expect_s3_class(fit, "idrfit")
  pred <- predict(fit, X)
  expect_equal(unname(pred$cdf), unname(fit$cdf))
})

test_that("a single ordered factor is interpolated linearly on its levels", {
  levels <- c("a", "b", "c", "d")
  X <- data.frame(f = factor(levels, levels = levels, ordered = TRUE))
  fit <- idr(c(0, 1), X[c(1, 4), , drop = FALSE], progress = FALSE)
  # CDF values are computed in single precision.
  expect_equal(
    predict(fit, X)$cdf[, 1],
    c(1, 2 / 3, 1 / 3, 0),
    tolerance = 1e-6
  )
})

test_that("prediction inputs are validated", {
  fit <- idr(c(0, 0, 1, 1), data.frame(x = rep(1, 4)), progress = FALSE)
  pred <- predict(fit, data.frame(x = 1))
  expect_error(cdf(pred, NA_real_), "must not contain NAs")
  expect_error(qpred(pred, NA_real_), "no NAs")
  # Integer vectors are documented as numeric and must be coerced.
  expect_silent(cdf(pred, 0L))
  expect_silent(qpred(pred, c(0L, 1L)))
})

test_that("invalid fit inputs give targeted errors instead of Rust panics", {
  X <- data.frame(x = as.double(1:4))
  expect_error(idr(c(1, 2, Inf, 4), X, progress = FALSE), "finite")
  expect_error(
    idr(c(1, 2, 3, 4), X, weights = c(1, NA, 1, 1), progress = FALSE),
    "finite non-negative"
  )
  expect_error(
    idr(c(1, 2, 3, 4), X, weights = rep(0, 4), progress = FALSE),
    "at least one weight"
  )
  expect_error(
    idr(c(1, 2, 3, 4), X, y_observed = rep(0, 4), progress = FALSE),
    "uncensored"
  )
  expect_error(
    idr(c(1, 2, 3, 4), X, y_observed = c(2, 1, 1, 1), progress = FALSE),
    "TRUE/1 or FALSE/0"
  )
  expect_error(
    idr(c(1, 2, 3, 4), X, pars = list(bogus = 1), progress = FALSE),
    "bogus"
  )
  X2 <- data.frame(a = as.double(1:4), b = as.double(4:1))
  expect_error(
    idr(c(1, 2, 3, 4), X2,
      groups = setNames(c(1, 1, 1), c("a", "b", "zzz")),
      orders = c(comp = 1), progress = FALSE
    ),
    "not in 'X'"
  )
  expect_error(
    idr(c(1, 2, 3, 4), X, orders = c(1), progress = FALSE),
    "named"
  )
})

test_that("partial pars lists are merged with the documented defaults", {
  X2 <- data.frame(a = as.double(1:4), b = as.double(4:1))
  fit <- idr(c(2, 1, 3, 5), X2, pars = list(verbose = FALSE), progress = FALSE)
  expect_s3_class(fit, "idrfit")
  fit_null <- idr(c(2, 1, 3, 5), X2, pars = NULL, progress = FALSE)
  expect_s3_class(fit_null, "idrfit")
})

test_that("predict matches columns by name and supports in-sample prediction", {
  X2 <- data.frame(a = as.double(1:5), b = c(0, 0, 10, 10, 10))
  fit <- idr(as.double(1:5), X2, progress = FALSE)
  p1 <- predict(fit, data.frame(a = 3, b = 10))
  p2 <- predict(fit, data.frame(b = 10, a = 3))
  expect_identical(p1$cdf, p2$cdf)
  expect_error(predict(fit, data.frame(foo = 3, bar = 10)), "same variables")
  # In-sample predictions when data is omitted, as documented.
  p_in <- predict(fit)
  expect_equal(unname(p_in$cdf), unname(fit$cdf))
})

test_that("idrbag returns predictions of class idr, as documented", {
  set.seed(7)
  y <- rnorm(20)
  X <- data.frame(x = rnorm(20))
  nd <- data.frame(x = rnorm(5))
  bag <- idrbag(y, X, newdata = nd, b = 2, p = 0.5, progress = FALSE)
  expect_s3_class(bag, "idr")
  expect_equal(nrow(cdf(bag, 0)), 5)
  expect_length(crps(bag, rnorm(5)), 5)

  grid <- c(-1, 0, 1)
  bag_grid <- idrbag(y, X,
    newdata = nd, b = 2, p = 0.5, grid = grid,
    progress = FALSE
  )
  expect_identical(bag_grid$points, grid)
  expect_identical(dim(bag_grid$cdf), c(5L, 3L))

  expect_error(
    idrbag(
      y,
      X,
      newdata = nd,
      b = 2,
      p = 0.5,
      grid = c(1, NA),
      progress = FALSE
    ),
    "without NAs"
  )
  expect_error(
    idrbag(y, X, newdata = nd, b = NA_real_, p = 0.5, progress = FALSE),
    "positive integer"
  )
})

test_that("pit is randomized only at jump points of the predictive CDF", {
  fit <- idr(c(0, 0, 1, 1), data.frame(x = rep(1, 4)), progress = FALSE)
  pred <- predict(fit, data.frame(x = c(1, 1)))
  # y strictly between jumps: the CDF is continuous there, PIT is deterministic.
  set.seed(99)
  expect_equal(pit(pred, c(1.3, 0.3)), c(1.0, 0.5))
  # y at a jump: the PIT must be randomized within (F(y-), F(y)].
  set.seed(1)
  vals <- pit(pred, c(1, 1))
  expect_true(all(vals >= 0.5 & vals <= 1))
})

test_that("isotonic_regression validates input and accepts integer vectors", {
  expect_equal(isotonic_regression(c(3L, 1L, 2L)), c(2, 2, 2))
  expect_error(isotonic_regression(c(1, NA, 3)), "finite")
  expect_error(
    isotonic_regression(c(3, 2, 1), weights = c(1, -1, 1)),
    "non-negative"
  )
  expect_error(isotonic_regression(c(1, 2, 3), X = c(1, 2)), "equal length")
  expect_error(
    isotonic_regression(c(3, 2, 1), weights = c(0, 0, 0)),
    "positive"
  )
})

test_that("print of a fit counts the distinct CDFs, not the observations", {
  y <- c(1, 2, 3, 4)
  n_printed <- function(...) {
    fit <- idr(y, ..., progress = FALSE)
    line <- grep("CDFs estimated", capture.output(print(fit)), value = TRUE)
    as.numeric(sub(".*: ", "", line))
  }
  expect_equal(n_printed(data.frame(a = c(1, 1, 1, 1))), 1)
  expect_equal(n_printed(data.frame(a = c(1, 2, 2, 3))), 3)
  # Zero-weight observations are dropped from the fit.
  expect_equal(
    n_printed(data.frame(a = c(1, 2, 2, 3)), weights = c(0, 1, 1, 1)),
    2
  )
  # The first two rows are permutations of each other, thus equal under "sd".
  X <- data.frame(a = c(1, 2, 3, 4), b = c(2, 1, 5, 6))
  expect_equal(n_printed(X), 4)
  expect_equal(n_printed(X, orders = c(sd = 1)), 3)

  # A fit that an earlier version saved does not contain the number.
  fit <- idr(y, X, progress = FALSE)
  fit$n_cdfs <- NULL
  expect_false(any(grepl("CDFs estimated", capture.output(print(fit)))))
})

test_that("infinite and too large counts are rejected with a clear message", {
  y <- c(2, 1, 4, 3)
  X <- data.frame(a = as.double(1:4), b = y)
  for (count in c(Inf, 3e9)) {
    expect_error(
      idrbag(y, X, b = count, p = 0.5, progress = FALSE),
      "'b' must be a positive integer"
    )
    expect_error(
      idrbag(y, X, b = 2, p = 0.5, n_jobs = count, progress = FALSE),
      "'n_jobs' must be a positive integer"
    )
    expect_error(
      idr(y, X, pars = list(max_iter = count), progress = FALSE),
      "'max_iter' should be a positive integer"
    )
  }
})

test_that("sd and icx orders reject groups with ordered factors", {
  y <- c(1, 2, 3)
  X <- data.frame(
    a = factor(c("lo", "hi", "mid"),
      levels = c("lo", "mid", "hi"), ordered = TRUE
    ),
    b = c(1, 3, 2)
  )
  for (order in c("sd", "icx")) {
    orders <- setNames(1, order)
    expect_error(
      idr(y, X, orders = orders, progress = FALSE),
      "ordered factors"
    )
    expect_error(
      idrbag(y, X, orders = orders, b = 2, p = 0.5, progress = FALSE),
      "ordered factors"
    )
    # A single variable, or a factor alone in its group, is ordered as usual.
    expect_s3_class(
      idr(y, X["a"], orders = orders, progress = FALSE),
      "idrfit"
    )
    alone <- idr(y, X,
      groups = c(b = 2, a = 1), orders = c(orders, comp = 2), progress = FALSE
    )
    expect_equal(alone$cdf, idr(y, X, progress = FALSE)$cdf)
  }
})

test_that("weights that round to zero count as zero", {
  X <- data.frame(x = as.double(1:4), z = c(1, 3, 2, 4))
  y <- c(1, 3, 2, 4)
  tiny <- rep(1e-60, 4)
  expect_error(
    idr(y, X["x"], weights = tiny, progress = FALSE),
    "at least one weight must be positive"
  )
  expect_error(
    idr(y, X["x"], c(1, 0, 0, 0), c(1e-60, 1, 1, 1), progress = FALSE),
    "at least one observation with positive weight must be uncensored"
  )
  # Multivariate fits compute in double precision.
  expect_equal(
    idr(y, X, weights = tiny, progress = FALSE)$cdf,
    idr(y, X, progress = FALSE)$cdf
  )
})

test_that("zero-weight observations do not count as uncensored", {
  X <- data.frame(x = as.double(1:3))
  y_observed <- c(TRUE, FALSE, FALSE)
  weights <- c(0, 1, 1)
  expect_error(
    idr(1:3, X, y_observed, weights, progress = FALSE),
    "uncensored"
  )
  expect_error(
    idrbag(1:3, X, y_observed, weights, b = 2, p = 0.5, progress = FALSE),
    "uncensored"
  )
})

test_that("integer64 and matrix columns are rejected by name", {
  # The storage format of bit64: the bits of a 64-bit integer in a double.
  as_integer64 <- function(x) {
    halves <- rbind(as.integer(x), ifelse(x < 0, -1L, 0L))
    bytes <- writeBin(as.vector(halves), raw(), endian = "little")
    structure(
      readBin(bytes, "double", n = length(x), endian = "little"),
      class = "integer64"
    )
  }
  y <- as.double(1:3)
  valid <- data.frame(a = y)
  fit <- idr(y, valid, progress = FALSE)

  int64 <- valid
  int64$a <- as_integer64(1:3)
  ensemble <- valid
  ensemble$a <- matrix(c(1, 2, 3, 2, 3, 4), 3)

  for (case in list(
    list(data = int64, message = "'a' in '%s' has class integer64"),
    list(data = ensemble, message = "'a' in '%s' is a matrix")
  )) {
    expect_rejected <- function(object, arg) {
      expect_error(object, sprintf(case$message, arg))
    }
    expect_rejected(idr(y, case$data, progress = FALSE), "X")
    expect_rejected(predict(fit, case$data), "data")
    expect_rejected(
      idrbag(y, valid,
        newdata = case$data, b = 2, p = 0.5, progress = FALSE
      ),
      "newdata"
    )
    expect_rejected(cdf(case$data, 2), "predictions")
    expect_rejected(qpred(case$data, 0.5), "predictions")
    expect_rejected(crps(case$data, y), "predictions")
    expect_rejected(pit(case$data, y), "predictions")
  }

  # A matrix with one column, such as the result of scale(), is fine.
  scaled <- valid
  scaled$a <- scale(y)
  expect_equal(idr(y, scaled, progress = FALSE)$cdf, fit$cdf)
  expect_equal(idr(y, unname(valid), progress = FALSE)$cdf, fit$cdf)
  expect_error(crps(data.frame(a = "x"), 1), "non-numeric variables")
  expect_error(
    idr(1, data.frame(a = "x"), progress = FALSE),
    "numeric or ordered factor variables"
  )
})

test_that("restored fits and predictions explain that the model is gone", {
  # What saveRDS() and readRDS(), or a parallel worker, do to an object.
  restore <- function(object) unserialize(serialize(object, NULL))
  X <- data.frame(a = as.double(1:4), b = c(1, 3, 2, 4))
  y <- c(1, 3, 2, 4)
  for (fit in list(
    idr(y, X["a"], progress = FALSE),
    idr(y, X, progress = FALSE)
  )) {
    restored <- restore(fit)
    expect_equal(capture.output(print(restored)), capture.output(print(fit)))
    expect_error(predict(restored), "no longer available")

    prediction <- predict(fit)
    restored <- restore(prediction)
    expect_equal(crps(restored, y), crps(prediction, y))
    expect_error(cdf(restored, 2), "no longer available")
    expect_error(qpred(restored, 0.5), "no longer available")
    expect_error(bscore(restored, 2, y), "no longer available")
    expect_error(qscore(restored, 0.5, y), "no longer available")
  }
})
