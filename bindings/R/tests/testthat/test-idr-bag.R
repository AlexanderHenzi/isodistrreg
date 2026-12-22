test_that("idrbag() single-dimensional", {
  x <- idrbag(
    c(1, 3, 2, 5), data.frame(x = 1:4),
    b = 100,
    p = 0.5,
    newdata = data.frame(x = c(1, 2.5, 4)),
    progress = FALSE
  )
  expect_equal(length(x$points), 4)
})

test_that("idrbag() single-dimensional censored", {
  x <- idrbag(
    c(1, 3, 2, 4), data.frame(x = 1:4), c(0, 0, 1, 0),
    b = 100,
    p = 0.5,
    newdata = data.frame(x = c(1, 2.5, 4)),
    grid = c(2, 3),
    progress = FALSE
  )
  expect_equal(length(x$points), 2)
})

test_that("idrbag() seed produces identical results across calls", {
  args <- list(
    y        = c(1, 3, 2, 5, 4, 2, 3),
    X        = data.frame(x = c(1, 4, 2, 6, 3, 2, 5)),
    b        = 20,
    p        = 0.6,
    newdata  = data.frame(x = c(1, 3, 5)),
    progress = FALSE,
    seed     = 42
  )
  fit1 <- do.call(idrbag, args)
  fit2 <- do.call(idrbag, args)
  expect_identical(fit1$cdf, fit2$cdf)
})

test_that("idrbag() measures p against the observations it can draw", {
  y <- c(2, 1, 4, 3, 6, 5, 8, 7)
  X <- data.frame(x = as.double(1:8))
  # A sample is smaller than the 8 observations, but not than the 3 with weight.
  expect_error(
    idrbag(
      y, X,
      weights = c(1, 1, 1, 0, 0, 0, 0, 0), b = 10, p = 0.7, progress = FALSE
    ),
    "'p' is too large"
  )
})

test_that("idrbag() rejects full-size samples without replacement", {
  y <- c(2, 1, 4, 3, 6, 5, 8, 7)
  X <- data.frame(x = as.double(1:8))
  # A sample would have all 8 observations.
  expect_error(
    idrbag(y, X, b = 10, p = 0.9, progress = FALSE),
    "'p' is too large"
  )

  single <- idrbag(y, X, b = 1, p = 0.9, progress = FALSE)
  expect_equal(single$cdf, idr(y, X, progress = FALSE)$cdf)
  bootstrap <- idrbag(y, X, b = 10, p = 0.9, replace = TRUE, progress = FALSE)
  expect_s3_class(bootstrap, "idr")
})

test_that("idrbag() gives the same predictions for a grid in any order", {
  bag <- function(grid) {
    idrbag(
      c(2, 1, 4, 3, 6, 5, 8, 7), data.frame(x = as.double(1:8)),
      newdata = data.frame(x = c(1, 4.5, 8)),
      b = 5, p = 0.5, grid = grid, seed = 1, progress = FALSE
    )
  }
  y <- c(2, 4, 7)
  sorted <- bag(c(1, 3, 5, 8))
  unsorted <- bag(c(5, 1, 8, 3))
  expect_equal(unsorted$points, sorted$points)
  expect_equal(unsorted$cdf, sorted$cdf)
  expect_equal(crps(unsorted, y), crps(sorted, y))
  expect_equal(
    pit(unsorted, y, randomize = FALSE),
    pit(sorted, y, randomize = FALSE)
  )
  expect_error(bag(numeric(0)), "non-empty")
})
