"""Regression tests for input validation at the Python binding boundary.

Each case used to raise a Rust panic (pyo3_runtime.PanicException) or silently
return wrong results; they must all be clean ValueErrors / correct values now.
"""

import re

import numpy as np
import pytest

from isodistrreg import IDR, fit_park, isotonic_regression, kaplan_meier


@pytest.fixture
def fit():
    return IDR([10.0, 20.0, 15.0, 30.0], [1.0, 2.0, 3.0, 4.0])


class TestPredictionNanValidation:
    def test_predict_nan_covariate(self, fit):
        with pytest.raises(ValueError, match="NaN"):
            fit.predict([np.nan])

    def test_cdf_nan_covariate(self, fit):
        with pytest.raises(ValueError, match="NaN"):
            fit.cdf([np.nan])

    def test_cdf_at_nan_response(self, fit):
        with pytest.raises(ValueError, match="NaN"):
            fit.cdf_at([2.0], [np.nan])

    def test_quantile_nan_covariate(self, fit):
        with pytest.raises(ValueError, match="NaN"):
            fit.quantile([np.nan], [0.5])

    def test_multivariate_nan_covariate(self):
        fit2 = IDR([1.0, 2.0, 3.0], np.array([[1.0, 0.0], [2.0, 1.0], [3.0, 2.0]]))
        with pytest.raises(ValueError, match="NaN"):
            fit2.cdf(np.array([[np.nan, 1.0]]))


class TestCdfGrid:
    def test_empty_covariates(self, fit):
        assert fit.cdf_grid(np.array([]), np.array([15.0])).shape == (0, 1)

    def test_nan_rejected(self, fit):
        with pytest.raises(ValueError, match="NaN"):
            fit.cdf_grid([np.nan], [15.0])

    def test_unsorted_rejected(self, fit):
        with pytest.raises(ValueError, match="sorted"):
            fit.cdf_grid([1.0, 3.0], [30.0, 10.0, 20.0])
        with pytest.raises(ValueError, match="sorted"):
            fit.cdf_grid([3.0, 1.0], [10.0, 20.0])

    def test_matches_cdf_at(self, fit):
        cov = np.array([1.0, 2.5, 4.0])
        thr = np.array([10.0, 20.0, 30.0])
        grid = fit.cdf_grid(cov, thr)
        reference = fit.cdf_at(cov[:, None], thr)
        np.testing.assert_allclose(grid, reference)

    def test_unsqueezed_univariate_fit(self):
        fit2 = IDR([1.0, 2.0, 3.0], np.array([[1.0], [2.0], [3.0]]))
        assert fit2.cdf_grid([1.0, 2.0], [1.0, 2.0]).shape == (2, 2)


class TestAllCensoredFit:
    def test_cdf_at_and_grid_are_zero(self):
        fit = IDR([1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 3.0, 4.0], y_observed=[False] * 4)
        np.testing.assert_array_equal(fit.cdf_at([2.0], [15.0]), [0.0])
        np.testing.assert_array_equal(
            fit.cdf_grid([1.0, 2.0], [1.5, 2.5]), np.zeros((2, 2))
        )


class TestSettingsValidation:
    @pytest.mark.parametrize(
        "settings",
        [{"max_iter": 0}, {"eps_abs": -1.0}, {"eps_rel": -1.0}, {"eps_abs": np.nan}],
    )
    def test_invalid_solver_settings(self, settings):
        X2 = np.array([[1.0, 0.0], [2.0, 1.0], [3.0, 2.0]])
        with pytest.raises(ValueError):
            IDR([1.0, 2.0, 3.0], X2, settings={"solver_settings": settings})


class TestFromCdfsValidation:
    def test_nan_rejected(self):
        with pytest.raises(ValueError, match="finite"):
            IDR.from_cdfs(
                np.array([[np.nan, 1.0]], dtype=np.float32), [1.0], [1.0, 2.0]
            )

    def test_out_of_range_rejected(self):
        with pytest.raises(ValueError, match=r"\[0, 1\]"):
            IDR.from_cdfs(np.array([[1.5, -0.5]], dtype=np.float32), [1.0], [1.0, 2.0])

    def test_non_monotone_rejected(self):
        with pytest.raises(ValueError, match="non-decreasing"):
            IDR.from_cdfs(np.array([[0.9, 0.1]], dtype=np.float32), [1.0], [1.0, 2.0])

    @pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_non_finite_covariates_and_thresholds_rejected(self, bad, dtype):
        # A single value has no neighbour to be compared with, and the lexicographic
        # order of rows is decided before their last column.
        bad = dtype(bad)
        with pytest.raises(ValueError, match="Covariates must be finite"):
            IDR.from_cdfs([[0.5, 1.0]], np.array([bad]), [1.0, 2.0])
        with pytest.raises(ValueError, match="Covariates must be finite"):
            X = np.array([[1.0, bad], [2.0, 1.0]], dtype)
            IDR.from_cdfs([[0.5, 1.0], [0.2, 1.0]], X, [1.0, 2.0])
        with pytest.raises(ValueError, match="Thresholds must be finite"):
            IDR.from_cdfs([[1.0]], [1.0], np.array([bad]))

    def test_valid_round_trip(self):
        fit = IDR.from_cdfs(np.array([[0.5, 1.0]], dtype=np.float32), [1.0], [1.0, 2.0])
        np.testing.assert_array_equal(fit.quantile([1.0], [0.5]), [1.0])


class TestIsotonicRegressionValidation:
    def test_nan_response(self):
        with pytest.raises(ValueError, match="NaN"):
            isotonic_regression([3.0, np.nan, 2.0])

    def test_nan_covariate(self):
        with pytest.raises(ValueError, match="NaN"):
            isotonic_regression([3.0, 1.0, 2.0], X=[1.0, np.nan, 3.0])

    @pytest.mark.parametrize(
        "weights", [[1.0, -1.0, 1.0], [1.0, np.nan, 1.0], [1.0, np.inf, 1.0]]
    )
    def test_bad_weights(self, weights):
        with pytest.raises(ValueError, match="finite non-negative"):
            isotonic_regression([3.0, 1.0, 2.0], sample_weight=weights)

    def test_all_zero_weights(self):
        with pytest.raises(ValueError, match="positive"):
            isotonic_regression([3.0, 1.0, 2.0], sample_weight=[0.0, 0.0, 0.0])

    def test_constraint_out_of_bounds(self):
        with pytest.raises(ValueError, match="out of bounds"):
            isotonic_regression([1.0, 2.0], constraints=[(5, 0)])

    def test_constraint_self_loop(self):
        with pytest.raises(ValueError, match="self-loop"):
            isotonic_regression([1.0, 2.0], constraints=[(0, 0)])

    def test_constraint_cycle(self):
        with pytest.raises(ValueError, match="cycle"):
            isotonic_regression([1.0, 2.0], constraints=[(0, 1), (1, 0)])

    def test_valid_constraint_still_works(self):
        np.testing.assert_array_equal(
            isotonic_regression([1.0, 2.0], constraints=[(1, 0)]), [1.5, 1.5]
        )


class TestKaplanMeierValidation:
    def test_nan_times(self):
        with pytest.raises(ValueError, match="NaN"):
            kaplan_meier([1.0, np.nan, 3.0], [1, 1, 1])

    def test_valid_inputs_still_work(self):
        times, survival = kaplan_meier([1.0, 2.0], [True, False])
        np.testing.assert_array_equal(times, [1.0])
        np.testing.assert_array_equal(survival, [0.5])


# Every entry point taking an event indicator shares one validator: a forced cast
# to bool would read any nonzero value as an event, so a 1 = censored / 2 = event
# status coding would fit as if nothing were censored.
INDICATOR_ENTRY_POINTS = {
    "IDR": lambda t, d: IDR(t, np.arange(len(t), dtype=float), y_observed=d),
    "kaplan_meier": lambda t, d: kaplan_meier(t, d),
    "fit_park": lambda t, d: fit_park(np.arange(len(t), dtype=float), t, d),
}


@pytest.mark.parametrize(
    "call", INDICATOR_ENTRY_POINTS.values(), ids=INDICATOR_ENTRY_POINTS
)
class TestEventIndicatorValidation:
    times = [1.0, 2.0, 3.0, 4.0]

    @pytest.mark.parametrize(
        "indicator",
        [
            [1, 0, 2, 1],
            [1.0, 0.0, np.nan, 1.0],
            np.array([1, 0, -1, 1], dtype=np.int8),
            np.array([1.0, 0.0, 0.5, 1.0], dtype=np.float32),
        ],
        ids=["two", "nan", "negative", "half"],
    )
    def test_non_binary_values_are_rejected(self, call, indicator):
        with pytest.raises(ValueError, match="0/1 or boolean"):
            call(self.times, indicator)

    @pytest.mark.parametrize(
        "indicator", [["yes", "no", "yes", "yes"], [1 + 0j, 0j, 1 + 0j, 1 + 0j]]
    )
    def test_non_numeric_dtypes_are_rejected(self, call, indicator):
        with pytest.raises(ValueError, match="boolean or 0/1"):
            call(self.times, indicator)

    @pytest.mark.parametrize(
        "indicator",
        [
            [True, False, True, True],
            [1, 0, 1, 1],
            [1.0, 0.0, 1.0, 1.0],
            np.array([1, 0, 1, 1], dtype=np.uint8),
            np.array([1, 0, 1, 1], dtype=np.float32),
        ],
        ids=["bool", "int", "float", "uint8", "float32"],
    )
    def test_binary_values_are_accepted(self, call, indicator):
        call(self.times, indicator)


TEMPORAL_ENTRY_POINTS = {
    "IDR y": lambda v: IDR(v, np.arange(len(v), dtype=float)),
    "IDR X": lambda v: IDR(np.arange(len(v), dtype=float), v),
    "IDR sample_weight": lambda v: IDR(
        np.arange(len(v), dtype=float), np.arange(len(v), dtype=float), sample_weight=v
    ),
    "cdf_at": lambda v: IDR([1.0, 2.0], [1.0, 2.0]).cdf_at([1.0] * len(v), v),
    "cdf_grid": lambda v: IDR([1.0, 2.0], [1.0, 2.0]).cdf_grid([1.0], v),
    "from_cdfs": lambda v: IDR.from_cdfs(np.eye(len(v), dtype=np.float32), v, v),
    "kaplan_meier": lambda v: kaplan_meier(v, [True] * len(v)),
    "fit_park": lambda v: fit_park(np.arange(len(v), dtype=float), v, [True] * len(v)),
    "isotonic_regression": lambda v: isotonic_regression(v),
}


@pytest.mark.parametrize(
    "call", TEMPORAL_ENTRY_POINTS.values(), ids=TEMPORAL_ENTRY_POINTS
)
@pytest.mark.parametrize(
    "values",
    [
        np.array([1, 2, 3], dtype="timedelta64[D]"),
        np.array([1, 2, 3], dtype="timedelta64[ns]"),
        np.array(["2020-01-01", "2020-01-02", "2020-01-03"], dtype="datetime64[D]"),
    ],
    ids=["timedelta-days", "timedelta-ns", "datetime"],
)
def test_temporal_dtypes_are_rejected_with_a_hint(call, values):
    # A forced cast would silently turn these into raw unit counts: [ns] values
    # near 1.6e18, and [h] values 24 times the [D] values of the same durations.
    with pytest.raises(ValueError, match=r"np\.timedelta64\(1"):
        call(values)


def test_temporal_pandas_series_is_rejected_before_conversion():
    pd = pytest.importorskip("pandas")
    durations = pd.Series(np.array([1, 2, 3], dtype="timedelta64[D]"))
    with pytest.raises(ValueError, match="timedelta64"):
        IDR(durations, [1.0, 2.0, 3.0])


@pytest.mark.parametrize(
    "call", TEMPORAL_ENTRY_POINTS.values(), ids=TEMPORAL_ENTRY_POINTS
)
@pytest.mark.parametrize(
    "values",
    [
        [np.timedelta64(1, "D"), np.timedelta64(36, "h"), np.timedelta64(2, "D")],
        [np.datetime64("2020-01-01"), np.datetime64("2020-01-02"), 3.0],
        np.array([np.timedelta64(1, "D"), 2.0, None], dtype=object),
    ],
    ids=["list-of-mixed-units", "list-with-a-float", "object-array"],
)
def test_temporal_scalars_are_rejected_with_a_hint(call, values):
    # None of these has a temporal dtype of its own, but the cast reads their elements
    # as raw unit counts just the same: 1 day and 36 hours as 1 and 36.
    with pytest.raises(ValueError, match=r"np\.timedelta64\(1"):
        call(values)


@pytest.mark.parametrize(
    "call", TEMPORAL_ENTRY_POINTS.values(), ids=TEMPORAL_ENTRY_POINTS
)
def test_temporal_pandas_dataframe_is_rejected_with_a_hint(call):
    pd = pytest.importorskip("pandas")
    durations = pd.DataFrame({"t": pd.to_timedelta([1, 2, 3], unit="D")})
    with pytest.raises(ValueError, match=r"np\.timedelta64\(1"):
        call(durations)


def test_structured_y_with_temporal_time_field_is_rejected_with_a_hint():
    y = np.array([(1, True), (2, False)], dtype=[("time", "m8[D]"), ("event", "?")])
    with pytest.raises(ValueError, match="timedelta64 times are not supported"):
        IDR(y, [1.0, 2.0])


THREE = [1.0, 2.0, 3.0]

# Every argument that must be 1-D, by its name, as a function of three values for it.
ONE_DIMENSIONAL_ARGUMENTS = {
    "IDR y": lambda v: IDR(v, THREE),
    "IDR sample_weight": lambda v: IDR(THREE, THREE, sample_weight=v),
    "IDR y_observed": lambda v: IDR(THREE, THREE, y_observed=v),
    "cdf_grid X": lambda v: IDR(THREE, THREE).cdf_grid(v, THREE),
    "cdf_grid y": lambda v: IDR(THREE, THREE).cdf_grid(THREE, v),
    "from_cdfs y": lambda v: IDR.from_cdfs(np.ones((1, 3)), [1.0], v),
    "from_cdfs global_cdf": lambda v: IDR.from_cdfs(
        np.ones((1, 3)), [[1.0, 1.0]], THREE, global_cdf=v
    ),
    "kaplan_meier y": lambda v: kaplan_meier(v, [1, 1, 1]),
    "kaplan_meier y_observed": lambda v: kaplan_meier(THREE, v),
    "kaplan_meier weight": lambda v: kaplan_meier(THREE, [1, 1, 1], v),
    "fit_park x": lambda v: fit_park(v, THREE, [1, 1, 1]),
    "fit_park y": lambda v: fit_park(THREE, v, [1, 1, 1]),
    "fit_park y_observed": lambda v: fit_park(THREE, THREE, v),
    "fit_park centers": lambda v: fit_park(THREE, THREE, [1, 1, 1], centers=v),
}

ARRAY_ARGUMENTS = ONE_DIMENSIONAL_ARGUMENTS | {
    "IDR X": lambda v: IDR(THREE, v),
    "predict X": lambda v: IDR(THREE, THREE).predict(v),
    "cdf X": lambda v: IDR(THREE, THREE).cdf(v),
    "cdf_at X": lambda v: IDR(THREE, THREE).cdf_at(v, 2.0),
    "cdf_at y": lambda v: IDR(THREE, THREE).cdf_at(2.0, v),
    "quantile X": lambda v: IDR(THREE, THREE).quantile(v, 0.5),
    "quantile q": lambda v: IDR(THREE, THREE).quantile(2.0, v),
    "from_cdfs X": lambda v: IDR.from_cdfs(np.ones((3, 1)), v, [1.0]),
    "isotonic_regression y": lambda v: isotonic_regression(v),
    "isotonic_regression X": lambda v: isotonic_regression(THREE, X=v),
    "isotonic_regression sample_weight": lambda v: isotonic_regression(
        THREE, sample_weight=v
    ),
}


@pytest.mark.parametrize(
    "argument, call",
    ONE_DIMENSIONAL_ARGUMENTS.items(),
    ids=ONE_DIMENSIONAL_ARGUMENTS,
)
class TestOneDimensionalArguments:
    def test_dataframe_is_not_read_by_its_labels(self, argument, call):
        # Iterating a DataFrame gives its column labels, 0, 1 and 2 here.
        pd = pytest.importorskip("pandas")
        with pytest.raises(ValueError, match="dimension"):
            call(pd.DataFrame(np.ones((3, 3))))

    @pytest.mark.parametrize(
        "values, ndim",
        [(np.ones((3, 1)), 2), (np.float64(1.0), 0)],
        ids=["column-vector", "scalar"],
    )
    def test_error_names_the_argument(self, argument, call, values, ndim):
        with pytest.raises(ValueError) as error:
            call(values)
        # pyo3 names the arguments it extracts itself in a note.
        text = " ".join([str(error.value), *getattr(error.value, "__notes__", [])])
        assert re.search(rf"\b{argument.split()[-1]}\b", text)
        assert "1-dimensional" in text
        assert f"with {ndim} dimensions" in text


def test_error_for_structured_y_names_y():
    y = np.ones((3, 1), dtype=[("time", "f8"), ("event", "?")])
    for call in (lambda: IDR(y, [1.0, 2.0, 3.0]), lambda: kaplan_meier(y)):
        with pytest.raises(ValueError, match="^y should be 1-dimensional"):
            call()


@pytest.mark.parametrize("call", ARRAY_ARGUMENTS.values(), ids=ARRAY_ARGUMENTS)
@pytest.mark.parametrize("convert", [list, np.array])
def test_complex_numbers_are_rejected(call, convert):
    with pytest.raises((TypeError, ValueError), match="complex|0/1 numeric|dtype"):
        call(convert([1 + 5j, 2.0, 3.0]))


class TestMaskedArrays:
    @pytest.mark.parametrize("call", ARRAY_ARGUMENTS.values(), ids=ARRAY_ARGUMENTS)
    @pytest.mark.parametrize("dtype", [np.float64, np.float32, np.int64])
    def test_masked_values_are_rejected(self, call, dtype):
        values = np.ma.masked_equal(np.array([1, 0, 1], dtype), 0)
        with pytest.raises(ValueError, match="masked"):
            call(values)

    def test_masked_time_field_of_structured_y_is_rejected(self):
        y = np.ma.array(
            [(1.0, True), (2.0, True), (3.0, False)],
            mask=[(False, False), (True, False), (False, False)],
            dtype=[("time", "f8"), ("event", "?")],
        )
        for call in (lambda: IDR(y, THREE), lambda: kaplan_meier(y)):
            with pytest.raises(ValueError, match="masked"):
                call()

    def test_masked_array_without_masked_values_is_accepted(self):
        y = np.array([3.0, 1.0, 2.0])
        weight = np.array([1, 2, 3])
        masked_y, masked_weight = np.ma.array(y), np.ma.array(weight, mask=[False] * 3)
        np.testing.assert_array_equal(
            IDR(masked_y, THREE, sample_weight=masked_weight).cdf(THREE),
            IDR(y, THREE, sample_weight=weight).cdf(THREE),
        )
        np.testing.assert_array_equal(
            isotonic_regression(masked_y, sample_weight=masked_weight),
            isotonic_regression(y, sample_weight=weight),
        )


class TestManyDimensions:
    # NumPy 2 allows 64 axes, rust-numpy 32.
    def test_too_many_input_axes_are_rejected(self, fit):
        assert fit.predict(np.ones((1,) * 32)).shape == (1,) * 32
        with pytest.raises(ValueError, match="at most 32 dimensions"):
            fit.predict(np.ones((1,) * 33))
        with pytest.raises(ValueError, match="at most 32 dimensions"):
            isotonic_regression(np.ones((1,) * 33))
        # These are searched for dates and durations first
        with pytest.raises(ValueError, match="at most 32 dimensions"):
            fit.predict(np.ones((1,) * 33, dtype=object))

    def test_too_many_output_axes_are_rejected(self, fit):
        # The CDF has an axis for the thresholds besides those of X.
        assert fit.cdf(np.ones((1,) * 31)).shape == (1,) * 31 + (4,)
        with pytest.raises(ValueError, match="at most 32 dimensions"):
            fit.cdf(np.ones((1,) * 32))


class TestSubsampleSizeDefaults:
    def _data(self):
        rng = np.random.default_rng(42)
        x = rng.uniform(size=50)
        return x + rng.normal(scale=0.3, size=50), x

    def test_subagging_defaults_to_half_the_data(self):
        y, x = self._data()
        default = IDR(y, x, subsamples=5, seed=1)
        explicit = IDR(y, x, subsamples=5, subsample_size=0.5, seed=1)
        np.testing.assert_array_equal(default.cdf(x), explicit.cdf(x))
        # Half-sample subagging must differ from the plain fit (the old default
        # silently reproduced it).
        plain = IDR(y, x)
        assert not np.array_equal(default.cdf(x), plain.cdf(x))

    def test_bootstrap_defaults_to_full_size(self):
        y, x = self._data()
        default = IDR(y, x, subsamples=5, replace=True, seed=1)
        explicit = IDR(y, x, subsamples=5, subsample_size=1.0, replace=True, seed=1)
        np.testing.assert_array_equal(default.cdf(x), explicit.cdf(x))

    def test_full_size_without_replacement_rejected(self):
        y, x = self._data()
        with pytest.raises(ValueError, match="plain fit"):
            IDR(y, x, subsamples=5, subsample_size=1.0)
        with pytest.raises(ValueError, match="plain fit"):
            IDR(y, x, subsamples=5, subsample_size=50)
        # A single full-size subsample is the plain fit and stays allowed.
        single = IDR(y, x, subsamples=1, subsample_size=1.0)
        plain = IDR(y, x)
        np.testing.assert_array_equal(single.cdf(x), plain.cdf(x))
