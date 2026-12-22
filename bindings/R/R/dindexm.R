#' Distributional index model (DIM)
#'
#' @description Fits distributional index model with user-specified index
#' function to training dataset. See the examples at the bottom to learn
#' how to specify a distributional single index model.
#'
#' @param formula object of class \code{formula} that describes the index
#'   model
#' @param indexfit function that fits the index model to training data. Should
#'   accept arguments \code{formula} and \code{data} and admit a \code{predict}
#'   method. Further arguments in \code{...} are passed to indexfit.
#'   See examples.
#' @param data \code{data.frame} containing the covariates of the index model
#'   and the response variable. The index model must use all rows, so remove
#'   rows with missing values first, and select a subset of the rows here
#'   instead of with an argument of \code{indexfit}.
#' @param response name of the response variable in \code{data}.
#' @param pars parameters for quadratic programming optimization (only relevant
#'   for multivariate index functions), see the idr method for the options.
#' @param progress display a progress bar while fitting the IDR step
#'   (\code{TRUE}, \code{FALSE} or \code{1}, \code{0}). Default is \code{TRUE};
#'   the bar is written to stderr.
#' @param ... further arguments passed to \code{indexfit}, for example
#'   \code{weights}. They are evaluated before \code{indexfit} is called, so
#'   refer to a variable in \code{data} as \code{data$w}, not as \code{w}.
#'   To predict for new data with an index model that has an offset, include the
#'   offset in \code{formula} with \code{\link[stats]{offset}}.
#'
#' @details
#' This function fits a distributional index model (DIM) to training data. The
#' DIM assumes that the response is more likely to attain higher values when the
#' values of the index function increases. The index function can be
#' estimated by parametric methods like \code{\link[stats]{lm}} or
#'  \code{\link[stats]{glm}} or also nonparametrically.
#'
#' The formal mathematical assumption of the DIM is that the conditional CDFs
#' \eqn{F_{y | g(X) = g(x)}(z)} at each fixed threshold \emph{z} decreases, as
#' \emph{g(x)} increases. Here \code{y} denotes the response, \code{x}, \code{X}
#' are the covariates in \code{data} and \code{g} is the index function
#' estimated by \code{indexfit}.
#'
#' Estimation is performed in two steps: \code{indexfit} is applied to
#' \code{data} to estimate the function \code{g}. With this estimate,
#' \code{\link{idr}} is applied with the pseudo-covariates \code{g(x)} and
#' response \code{y}.
#'
#' @return
#' Object of class \code{dindexfit}: A list containing the index model (first
#' component) and the IDR fit on the pseudo-data with the index as covariate
#' (second component).
#'
#' @seealso
#' \code{\link{idr}} for more information on IDR,
#' \code{\link{predict.dindexfit}} for (out-of-sample) predictions based on a
#' model with with \code{dindexm}.
#'
#' @references
#' Alexander Henzi, Gian-Reto Kleger & Johanna Ziegel (2021) Distributional
#' (Single) Index Models, Journal of the American Statistical Association.
#' \doi{10.1080/01621459.2021.1938582}
#'
#' @export
#'
#' @examples
#' n <- 1000
#' X <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
#' y <- rnorm(n, 1 - X[, 1] + X[, 2]^2 / 3 - (1 - X[, 3]) * (1 + X[, 3]) / 2)
#' data <- cbind(y = y, as.data.frame(X))
#'
#' ## data for out-of-sample prediction
#' newX <- data.frame(x1 = rnorm(10), x2 = rnorm(10), x3 = rnorm(10))
#'
#' ## linear regression model for index
#' model <- dindexm(
#'   formula = y ~ poly(x1, degree = 2) + poly(x2, degree = 2) +
#'     poly(x3, degree = 2),
#'   indexfit = lm,
#'   response = "y",
#'   data = data
#' )
#' pred <- predict(model, data = newX)
#'
#' ## plot
#' plot(pred, 1, main = "LM based DIM")
#' grd <- pred$points
#' trueCdf <- pnorm(
#'   grd,
#'   1 - newX[1, 1] + newX[1, 2]^2 / 3 - (1 - newX[1, 3]) * (1 + newX[1, 3]) / 2
#' )
#' points(grd, trueCdf, type = "l", col = 2)
dindexm <- function(
  formula, indexfit, data, response,
  pars = list(
    verbose = FALSE, eps_abs = 1e-5, eps_rel = 1e-5,
    max_iter = 10000L
  ), progress = TRUE, ...
) {
  # A subset often refers to the columns of 'data' and has no value here.
  subset <- match("subset", names(substitute(list(...)))) - 1L
  if (!is.na(subset) && !is.null(tryCatch(...elt(subset), error = identity))) {
    stop("'subset' is not supported; select the rows in 'data' instead")
  }
  # Functions like lm() evaluate 'weights' and 'offset' in 'data' and the
  # environment of 'formula', where the symbols ..1, ..2 that stand for the
  # arguments in '...' are unknown, so pass vectors by value. Other arguments,
  # such as the family for glm(), stay symbols to keep the stored call short.
  dots <- list(...)
  symbolic <- !vapply(dots, function(x) is.null(x) || is.atomic(x), logical(1))
  dots[symbolic] <- lapply(sprintf("..%d", which(symbolic)), as.name)
  indexFit <- do.call(
    "indexfit",
    c(list(formula = formula, data = quote(data)), dots)
  )
  X <- predict(indexFit)
  if (!(is.numeric(X) && (is.matrix(X) || is.vector(X) || is.array(X)))) {
    stop("predict method for 'indexfit' must return numeric matrix or vector")
  }
  if (is.array(X) && length(attributes(X)$dimnames) == 1) {
    X <- matrix(c(X), ncol = 1)
  }
  X <- as.data.frame(X)
  if (nrow(X) != nrow(data) || anyNA(X)) {
    stop(
      "the index model must give a prediction for each row of 'data'; ",
      "remove rows with missing values"
    )
  }
  colnames(X) <- paste0("x", seq_len(ncol(X)))
  idrFit <- idr(
    y = data[, response, drop = TRUE], X = X, pars = pars,
    progress = progress
  )
  structure(list(indexFit = indexFit, idrFit = idrFit), class = "dindexfit")
}

#' Predict method for distributional index model (DIM)
#'
#' @description Prediction based on distributional index model fit.
#'
#' @method predict dindexfit
#'
#' @param object DIM fit (object of class \code{"dindexfit"}).
#' @param data optional \code{data.frame} containing variables with which to
#'   predict. In-sample predictions are returned if this is omitted.
#' @param digits number of decimal places for the predictive CDF. Accepted for
#'   backwards compatibility but currently ignored (a warning is issued once
#'   per session); predictions are returned at full precision.
#' @param interpolation interpolation method for univariate index, ignored at
#'   this time. Only linear is supported for a univariate index, multivariate
#'   uses midpoint.
#' @param asplitAvail kept for backwards compatibility, ignored.
#' @param ... further arguments passed to the index prediction function.
#'
#' @return
#' A list of predictions, as for \code{\link{predict.idrfit}}.
#'
#' @export
#'
#' @seealso
#' Examples in \code{\link{dindexm}}.
predict.dindexfit <- function(
  object, data = NULL, digits = NULL,
  interpolation = NULL, asplitAvail = NULL, ...
) {
  indexFit <- object$indexFit
  idrFit <- object$idrFit
  if (is.null(data)) {
    return(predict(idrFit, digits = digits, interpolation = interpolation))
  }

  # lm() and glm() add the values of an offset vector for the training data to
  # the predictions for any data.
  model_call <- if (is.list(indexFit)) indexFit$call
  if (is.call(model_call) && !is.null(model_call$offset)) {
    stop(
      "the index model was fitted with an offset vector, which does not apply ",
      "to new data; include the offset in 'formula' instead"
    )
  }
  indexPred <- as.data.frame(predict(indexFit, data, ...))
  if (is.array(indexPred)) {
    colnx <- length(attributes(indexPred)$dimnames)
    indexPred <- matrix(c(indexPred), ncol = colnx)
  }
  indexPred <- as.data.frame(indexPred)
  if (nrow(indexPred) != nrow(data)) {
    stop("the index model must give a prediction for each row of 'data'")
  }
  colnames(indexPred) <- paste0("x", seq_len(ncol(indexPred)))

  predict(
    object = idrFit, data = indexPred, digits = digits,
    interpolation = interpolation
  )
}
