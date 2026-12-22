# The simulation example is not part of the built package.
path <- test_path("..", "..", "simulation_example_functions.R")

test_that("crps scores the predictions of the simulation example", {
  skip_if_not(file.exists(path))
  source(path, local = TRUE)

  set.seed(1)
  x <- runif(40, 0, 10)
  data <- data.frame(y = rgamma(40, shape = sqrt(x)), x = x)
  newdata <- data.frame(x = c(1, 5, 9))
  y <- c(0.5, 2, 5)
  suppressMessages(suppressWarnings(
    pred <- probPredict(
      probFit("idrbag", data), newdata,
      y = data$y, digits = 6, b = 3
    )
  ))
  expect_length(pred, 3)

  # Compare with the integral that defines the CRPS.
  integrals <- mapply(function(p, y) {
    knots <- sort(c(p$points, y))
    left <- knots[-length(knots)]
    values <- stepfun(p$points, c(0, p$cdf))(left)
    sum((values - (y <= left))^2 * diff(knots))
  }, pred, y)
  expect_equal(crps(pred, y), integrals)
})
