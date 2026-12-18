# isodistrreg (development version)

* Python: support for free-threaded CPython 3.15+. Wheels now come in two
  flavours per platform: the stable ABI for CPython 3.13 and 3.14, and the
  PEP 803 stable ABI (`abi3t`) for CPython 3.15+, which loads on both the
  GIL-enabled and the free-threaded build. A fitted `IDR` can be shared between
  threads.
* Python: reading `X` or `thresholds` could fail with
  `PanicException: AlreadyBorrowed` while another thread passed the array to a
  method, as in `fit.predict(fit.X)`, and on free-threaded Python while other
  threads read it too.
* Python: the first fits with `progress=True` in a process, started from several
  threads at once, could deadlock.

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
