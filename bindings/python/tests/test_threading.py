"""Sharing fitted models across threads.

Mostly for free-threaded Python (3.15t and later), where threads really do run the
extension at the same time. With the GIL, threads only overlap while one of them
runs without it, as fits and predictions do.
"""

import ast
import subprocess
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


PROGRESS_FITS = """
import builtins, gc, threading, time
import numpy as np
from isodistrreg import IDR

real_import = builtins.__import__

def slow_import(name, *args, **kwargs):
    if name == "sys":
        time.sleep(0.2)  # releases the GIL
        gc.collect()  # stops the world on free-threaded Python
    return real_import(name, *args, **kwargs)

builtins.__import__ = slow_import
barrier = threading.Barrier(4)

def fit():
    barrier.wait()
    IDR(np.arange(50.0), np.arange(50.0), progress=True)

threads = [threading.Thread(target=fit) for _ in range(4)]
for t in threads:
    t.start()
for t in threads:
    t.join()
"""


def test_concurrent_progress_fits_do_not_deadlock():
    # With a progress bar, a fit first checks for Jupyter, which runs `import sys`. No
    # thread may wait for another's check while attached to the interpreter: Python code
    # in the check that releases the GIL or stops the world (here a slow import hook, to
    # widen the window) would deadlock the process. A subprocess, so that a hang fails
    # the test instead of the test run.
    subprocess.run(
        [sys.executable, "-c", PROGRESS_FITS],
        check=True,
        capture_output=True,
        timeout=30,
    )


# Stand-ins for a Jupyter kernel, which is recognised by its ipykernel module, and for
# the widget libraries, recording what happens to the bar.
PROGRESS_IN_NOTEBOOK = """
import sys
from types import ModuleType

import numpy as np
from isodistrreg import IDR

bars = []

class Widget:
    def __init__(self, children=(), **kwargs):
        self.children = tuple(children)
        self.__dict__.update(kwargs)

class IntProgress(Widget):
    def __init__(self, **kwargs):
        self.values = []
        super().__init__(**({"value": 0} | kwargs))
        bars.append(self)

    def __setattr__(self, name, value):
        if name == "value":
            self.values.append(value)
        super().__setattr__(name, value)

def module(name, **attributes):
    module = sys.modules[name] = ModuleType(name)
    module.__dict__.update(attributes)
    return module

def fit():
    return IDR(np.arange(50.0), np.arange(50.0), progress=True)

module("ipykernel")
display = module("IPython.display", display=lambda widget: None)
module("IPython", display=display)
module("ipywidgets", IntProgress=IntProgress, HTML=Widget, HBox=Widget)
"""


def run_in_notebook(code):
    # In a subprocess, as the bar stays in notebook mode once it has been there.
    return subprocess.run(
        [sys.executable, "-c", PROGRESS_IN_NOTEBOOK + code],
        capture_output=True,
        text=True,
        timeout=30,
    )


@pytest.mark.parametrize("missing", ["ipywidgets", "IPython.display"])
def test_progress_in_notebook_without_widgets(missing):
    # ipykernel does not depend on ipywidgets. The bar is then written to stderr.
    result = run_in_notebook(
        f"sys.modules[{missing!r}] = None; assert len(fit().thresholds) == 50"
    )
    assert result.returncode == 0, result.stderr
    assert "Fitting IDR" in result.stderr


def test_progress_widget_fills_up():
    result = run_in_notebook("fit(); print([(b.max, b.value, b.values) for b in bars])")
    assert result.returncode == 0, result.stderr
    [(maximum, value, values)] = ast.literal_eval(result.stdout)
    assert values[0] == 1 and values == sorted(values)
    assert value == maximum > 1
