test_that("dindexm passes weights and offset on to the index model", {
  set.seed(1)
  d <- data.frame(x = rnorm(50), o = runif(50), w = runif(50))
  d$y <- rpois(50, exp(d$x / 2))

  fit <- dindexm(
    y ~ x, lm, d, "y",
    progress = FALSE, weights = d$w, offset = d$o
  )
  direct <- lm(y ~ x, d, weights = w, offset = o)
  expect_equal(coef(fit$indexFit), coef(direct))
  index <- data.frame(x1 = unname(predict(direct)))
  expect_equal(fit$idrFit$cdf, idr(d$y, index, progress = FALSE)$cdf)

  fit <- dindexm(
    y ~ x, glm, d, "y",
    progress = FALSE, family = poisson, weights = d$w
  )
  direct <- glm(y ~ x, poisson, d, weights = w)
  expect_equal(coef(fit$indexFit), coef(direct))
  new <- data.frame(x = c(-1, 0, 1))
  index <- data.frame(x1 = unname(predict(direct, new)))
  expect_equal(predict(fit, new)$cdf, predict(fit$idrFit, index)$cdf)
  # The stored call, which print() shows, does not include the whole family.
  expect_false(is.function(fit$indexFit$call$family))

  fit <- dindexm(
    y ~ x, loess, d, "y",
    progress = FALSE, weights = d$w, span = 0.9
  )
  direct <- loess(y ~ x, d, weights = w, span = 0.9)
  expect_equal(fitted(fit$indexFit), fitted(direct))
})

test_that("dindexm accepts index model arguments forwarded by a wrapper", {
  d <- data.frame(y = c(1, 3, 2, 5, 4), x = 1:5, w = c(1, 1, 2, 2, 1))
  wrapper <- function(formula, ...) {
    dindexm(formula, lm, d, "y", progress = FALSE, ...)
  }
  fit <- wrapper(y ~ x, weights = d$w)
  expect_equal(coef(fit$indexFit), coef(lm(y ~ x, d, weights = w)))
  fit <- wrapper(y ~ x, weights = NULL)
  expect_equal(coef(fit$indexFit), coef(lm(y ~ x, d)))
})

test_that("new data need an offset in the formula", {
  d <- data.frame(y = c(1, 3, 2, 5, 4, 6), x = 1:6, o = c(0, 3, 0, 3, 0, 3))
  for (model in list(lm, glm)) {
    fit <- dindexm(y ~ x, model, d, "y", progress = FALSE, offset = d$o)
    in_formula <- dindexm(y ~ x + offset(o), model, d, "y", progress = FALSE)
    expect_equal(predict(fit)$cdf, predict(in_formula)$cdf)
    for (rows in list(6:1, 1:2, c(1:6, 1:6))) {
      new <- d[rows, ]
      expect_error(predict(fit, new), "offset vector")
      expected <- predict(in_formula)$cdf[rows, ]
      expect_equal(predict(in_formula, new)$cdf, expected)
    }
  }
})

test_that("dindexm rejects a subset, also one with as many rows", {
  d <- data.frame(y = c(1, 3, 2, 5, 4), x = 1:5)
  for (subset in list(1:4, 5:1, c(1, 1, 2, 3, 4))) {
    expect_error(
      dindexm(y ~ x, lm, d, "y", progress = FALSE, subset = subset),
      "'subset' is not supported"
    )
  }
  expect_error(
    dindexm(y ~ x, lm, d, "y", progress = FALSE, subset = x > 2),
    "'subset' is not supported"
  )
  wrapper <- function(...) dindexm(y ~ x, lm, d, "y", progress = FALSE, ...)
  expect_error(wrapper(subset = x > 2), "'subset' is not supported")
  expect_s3_class(wrapper(subset = NULL), "dindexfit")
  fit <- dindexm(y ~ x, lm, d, "y", progress = FALSE, subset = NULL)
  expect_s3_class(fit, "dindexfit")
})

test_that("dindexm reports rows without an index", {
  d <- data.frame(y = c(1, 3, 2, 5, 4, 6), x = c(1, 2, NA, 4, 5, 6))
  message <- "each row of 'data'; remove rows with missing values"
  expect_error(dindexm(y ~ x, lm, d, "y", progress = FALSE), message)
  expect_error(
    dindexm(y ~ x, lm, d, "y", progress = FALSE, na.action = na.exclude),
    message
  )
  d <- d[-3, ]
  expect_s3_class(dindexm(y ~ x, lm, d, "y", progress = FALSE), "dindexfit")
})
