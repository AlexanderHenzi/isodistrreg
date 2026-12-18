"""Sharing fitted models across threads.

Mostly for free-threaded Python (3.15t and later), where threads really do run the
extension at the same time. With the GIL, threads only overlap while one of them
runs without it, as fits and predictions do.
"""

import sys
import sysconfig
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from isodistrreg import IDR

THREADS = 8


def run_concurrently(fn, repeat):
    """Call ``fn()`` ``repeat`` times in each of ``THREADS`` threads, started together,
    and return all results. An exception in any thread, Rust panics included, is
    re-raised here."""
    barrier = threading.Barrier(THREADS)

    def worker():
        barrier.wait()
        return [fn() for _ in range(repeat)]

    with ThreadPoolExecutor(THREADS) as ex:
        futures = [ex.submit(worker) for _ in range(THREADS)]
        return [result for f in futures for result in f.result()]


@pytest.mark.skipif(
    not sysconfig.get_config_var("Py_GIL_DISABLED"), reason="needs free-threaded Python"
)
def test_gil_stays_disabled():
    # Importing an extension that does not declare free-threading support re-enables
    # the GIL, and the tests below would then pass without testing anything.
    assert not sys._is_gil_enabled()


@pytest.fixture(scope="module")
def data():
    rng = np.random.default_rng(0)
    n = 1000
    x = rng.normal(size=n)
    y = x + rng.normal(size=n)
    # Highly correlated covariates make most pairs comparable, so the partial-order
    # fit has real structure to work through.
    n2 = 200
    z = rng.normal(size=n2)
    x2 = np.column_stack([z, z + 0.05 * rng.normal(size=n2)])
    y2 = z + rng.normal(size=n2)
    return {"univariate": (y, x), "bivariate": (y2, x2)}


@pytest.fixture(scope="module", params=["univariate", "bivariate"])
def model(request, data):
    y, X = data[request.param]
    return IDR(y, X), X


@pytest.mark.parametrize("attribute", ["X", "thresholds"])
def test_concurrent_attribute_reads(model, attribute):
    # Every read creates a new read-only view of the same buffer. None of them may claim
    # it exclusively in rust-numpy's borrow tracker, or concurrent reads would panic
    # with AlreadyBorrowed.
    fit, _ = model
    expected = np.array(getattr(fit, attribute))
    for array in run_concurrently(lambda: getattr(fit, attribute), repeat=2000):
        assert not array.flags.writeable
        assert np.array_equal(array, expected)


def test_attribute_reads_during_predictions(model):
    # predict() keeps a rust-numpy read borrow of its input while it runs without the
    # GIL. With fit.X as that input, reads of fit.X in other threads overlap that
    # borrow, with the GIL too, and must not conflict with it.
    fit, _ = model
    X = fit.X
    expected = np.array(X)

    def predict_and_read():
        fit.predict(X)
        return fit.X

    for array in run_concurrently(predict_and_read, repeat=50):
        assert np.array_equal(array, expected)


def test_concurrent_predictions_match_serial(model):
    fit, X = model
    q = np.linspace(0.01, 0.99, len(X))

    def predict():
        return fit.predict(X), fit.cdf(X[:20]), fit.quantile(X, q)

    expected = predict()
    for result in run_concurrently(predict, repeat=10):
        for actual, want in zip(result, expected):
            np.testing.assert_array_equal(actual, want)


@pytest.mark.parametrize("kind", ["univariate", "bivariate"])
def test_concurrent_fits_match_serial(data, kind):
    y, X = data[kind]
    expected = IDR(y, X).predict(X)
    for actual in run_concurrently(lambda: IDR(y, X).predict(X), repeat=2):
        np.testing.assert_array_equal(actual, expected)
