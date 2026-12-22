test_that("R survives unloading the package while a fit is alive", {
  path <- getNamespaceInfo("isodistrreg", "path")
  # A source tree loaded by pkgload cannot be loaded in another process.
  skip_if_not(file.exists(file.path(path, "Meta", "package.rds")))

  script <- tempfile(fileext = ".R")
  on.exit(unlink(script))
  writeLines(c(
    sprintf("lib <- %s", deparse(dirname(path))),
    "library(isodistrreg, lib.loc = lib)",
    "fit <- idr(c(1, 3, 2), data.frame(x = 1:3), progress = FALSE)",
    "dropped <- idr(c(1, 3, 2), data.frame(x = 1:3), progress = FALSE)",
    "before <- predict(fit)$cdf",
    "unloadNamespace('isodistrreg')",
    "stopifnot(!isNamespaceLoaded('isodistrreg'))",
    # Runs the finalizer of the dropped fit.
    "rm(dropped)",
    "invisible(gc())",
    "library(isodistrreg, lib.loc = lib)",
    "stopifnot(identical(predict(fit)$cdf, before))",
    # Quitting runs the finalizers of all objects that are still alive.
    "unloadNamespace('isodistrreg')"
  ), script)
  status <- system2(
    file.path(R.home("bin"), "Rscript"), shQuote(script),
    stdout = FALSE, stderr = FALSE
  )
  expect_identical(status, 0L)
})
