# isodistrreg 0.6.3

* R: `crps()` is `Inf` for predictive CDFs that end below 1, as from censored
  fits. It ignored the missing mass, which gave much too good scores.
* R: `isotonic_regression()` with covariates returns one fit per observation in
  input order, as documented, instead of one per distinct covariate.
* R: `idrbag()` without a `seed` follows `set.seed()`, and sorts `grid` again.
* Python: `solver_settings` for a univariate covariate are an error. They
  switched to the multivariate solver without a warning.
* Python: `IDR.from_cdfs()` needs the new arguments `decreasing` and `X_order`
  to rebuild multivariate models with these settings.
* Python: multivariate models pickled by earlier versions cannot be loaded.
* Rust: `empirical_cdf()` and `kaplan_meier()` no longer take the total weight.
* Subagging only draws observations with positive weight, and fractional
  subsample sizes refer to these. CDFs of uncensored data now end at 1.
* Univariate fits with many observations per covariate value are more accurate.
  Rounding errors added up to 0.01 for a million observations. Smaller errors
  remain for unequal weights and for censored data.
* Hazard-rate fits no longer panic or return values above 1 for large data or
  very small survival probabilities. Multivariate ones could be off by 0.3 once
  the survival of a covariate reached zero.
* Fixed quantiles that were too large because a censored or hazard-rate CDF
  decreased by a rounding error, or were in the wrong order between covariates.
* Rounding no longer makes covariates incomparable under the `"icx"` order.
* Censored multivariate fits with a few hundred covariates no longer overflow
  the stack. More than 8192 distinct covariates are an error.
* Fixed censored fits with very unequal weights, or weights that are zero in
  single precision. In univariate fits, weights that sum to more than 1.7e38
  are an error.
* `convergence_fraction` is 1 instead of 0 for fits that need no iterations.
* Python: masked values, dates and durations in lists, and data frames passed
  for one-dimensional arguments are rejected. They were read as numbers.
* Python: `isotonic_regression()` returns broadcast results in the right
  positions, keeps multidimensional covariates of weight zero, supports zero
  weights with `constraints`, empty input and scalars, and rejects infinite
  responses and invalid `constraints`.
* Python: models of a one-dimensional `X` with `X_order` take and return
  one-dimensional covariates, no longer columns.
* Python: `kaplan_meier()` ignores observations with weight zero, and treats
  -0.0 as 0.0.
* Python: `IsotonicDistributionalRegressor.score()` accepts structured
  outcomes without censoring.
* Python: `fit_park(parallel=True)` no longer hangs in forked processes, and
  the progress bar works in Jupyter without ipywidgets.
* R: the survival functions reject event indicators other than 0 and 1, such as
  factors and 1/2 codes, which they misread.
* R: `idr()` applies `orders` also if `X` has no column names, and rejects
  integer64 columns, which it misread, and ordered factors in `"sd"` and
  `"icx"` groups.
* R: `crps()`, `pit()` and `qscore()` handle infinite and missing values.
* R: unloading the package no longer crashes the session. Fits restored with
  `readRDS()` can be printed.
* R: `dindexm()` passes `weights` and `offset` on to the index model, and
  `plot()` for predictions has a `do.points` argument.

# isodistrreg 0.6.2

* Python: fixed wrong multivariate fits when `X` is Fortran-ordered, as
  `df[cols].to_numpy()` often is. Any memory layout is now read correctly.
* Python: support for free-threaded CPython 3.15+, and thread-safety fixes.

# isodistrreg 0.6.1

* Python: censored outcomes can be passed as one structured (time, event) array.
* Python: `IsotonicDistributionalRegressor` follows scikit-learn conventions;
  its settings move from `fit()` to the constructor (breaking).
* Python: stricter input validation, and `fit_park` fixes.
* Minimum Rust version 1.91; updated dependencies.

# isodistrreg 0.6.0

* Multivariate (partial order) fits now use a quadratic-program solver built
  into the package instead of OSQP. Installation no longer needs CMake or a C
  toolchain, which removes a class of installation failure on platforms where
  CMake is absent or misconfigured. `pars` keeps the same options with the same
  meanings and the same defaults, so existing code fits the same models.
* Multivariate fits are much faster — an order of magnitude and more on
  stochastic-dominance fits of realistic size, several-fold under the
  hazard-rate order. The solver exploits that each threshold's program is
  isotonic regression on a fixed graph: consecutive thresholds are finished
  from the previous threshold's pool structure under a rigorous optimality
  certificate whenever that structure still fits, and each covariate's fitted
  CDF is written as exactly 0 or 1 outside its data-determined transition
  window, shrinking every solve to the covariates actually in transition.
* Multivariate fitted CDFs are now exactly monotone — non-decreasing across
  thresholds and ordered along the covariate partial order, bitwise rather
  than up to solver tolerance. `diagnostic$precision` now reports the largest
  round-off violation absorbed in either direction (previously: across
  thresholds only).
* Fixed two failures on hazard-rate-order fits of larger datasets: one aborted
  the fit outright, the other silently reported full convergence. Both are now
  reported through `diagnostic$convergence_fraction`.
* `diagnostic$convergence_fraction` now reports what it documents. It could
  previously only ever be `1`, so a fit that did not converge was
  indistinguishable from one that did.
* Rust users: `Config`'s `osqp_settings` field is now `solver_settings`, and its
  type is owned by the crate rather than by the solver. Python users: the
  `"osqp_settings"` settings key is now `"solver_settings"`; the keys inside it
  are unchanged.

# isodistrreg 0.5.2

* Faster fitting and prediction, especially for censored and larger datasets.
* Fixed an incorrect fit when data mixed negative and positive zero (`-0`/`0`).
* Fixed a prediction rounding bug that could break quantile monotonicity in the
  covariate.
* Updated Rust and R build dependencies.

# isodistrreg 0.5.1

* `idrbag()` now returns a proper `"idr"` prediction object and validates its
  `newdata`/`grid` inputs.
* Fixed `crps()` for CDFs with one or two jump points and for scalar `y`, and
  `pit()` to randomize only at actual jump points.
* Fixed ordered factor covariates and by-name column matching in `idr()`,
  `idrbag()` and `predict.idrfit()`, which now also returns in-sample
  predictions when `data` is omitted.
* `pars` is now merged with the documented defaults, and
  `isotonic_regression()` validates its inputs.
* Invalid inputs now raise targeted R errors instead of Rust panics, and the
  progress bar is written to stderr.
* Removed the inoperative `bounds`, `col.bounds` and `lty.bounds` arguments of
  `plot.idr()`, validated `index`, and corrected the documentation.

# isodistrreg 0.5.0

* switched core computations to f32 for performance

# isodistrreg 0.4.2

* improve performance for the partial order case under censoring

# isodistrreg 0.4.1

* improve performance for the total order case under censoring

# isodistrreg 0.4.0

* add support for right-censored outcomes in `idr` and `idrbag` for partial
  orders

# isodistrreg 0.3.0

* add support for right-censored outcomes in `idr` and `idrbag` for total
  orders

# isodistrreg 0.2.0

* add weights to `idr` function

# isodistrreg 0.1.0

* isodistrreg is now on CRAN: https://CRAN.R-project.org/package=isodistrreg
* removed argument `asplitAvail` from the functions. The package now requires
  R version 3.6 or newer
