import numpy as np
import pytest

from isodistrreg import isotonic_regression


@pytest.mark.parametrize(
    "X, y, w, expected",
    [
        ([1, 2, 3], [4, 3, 2], None, [3, 3, 3]),
        ([1, 2, 3], [4, 3, 2], [2] * 3, [3, 3, 3]),
    ],
)
def test_isotonic_regression(X, y, w, expected):
    result = isotonic_regression(y, X, w)
    assert result.shape == np.array(expected).shape
    assert np.allclose(result, expected)


def test_memory_layout_does_not_change_the_fit():
    # Rows 2 and 3 are incomparable, so only the pair (2, 4) is pooled. Read in memory
    # order, the Fortran-ordered matrix would be a chain with a different fit.
    X = np.array([[1.0, 10.0], [2.0, 30.0], [3.0, 20.0], [4.0, 40.0]])
    y = np.array([1.0, 4.0, 2.0, 3.0])
    expected = [1.0, 3.5, 2.0, 3.5]
    np.testing.assert_allclose(isotonic_regression(y, X), expected)

    X_fortran = np.asfortranarray(X)
    assert X_fortran.flags.f_contiguous and not X_fortran.flags.c_contiguous
    np.testing.assert_allclose(isotonic_regression(y, X_fortran), expected)

    X_reversed, y_reversed = X[::-1].copy()[::-1], y[::-1].copy()[::-1]
    assert not X_reversed.flags.c_contiguous and not y_reversed.flags.c_contiguous
    np.testing.assert_allclose(isotonic_regression(y_reversed, X_reversed), expected)


def test_broadcasting():
    # 1-dim index covariate
    assert isotonic_regression(np.arange(10), sample_weight=1.0).shape == (10,)
    assert isotonic_regression(np.arange(10), sample_weight=np.arange(10)).shape == (
        10,
    )
    # waiting for https://github.com/PyO3/rust-numpy/pull/496 assert isotonic_regression(np.arange(10), sample_weight=np.arange(10).reshape(-1, 1)).shape == (10, 1)
    assert isotonic_regression(
        np.arange(10), sample_weight=np.arange(10).reshape(1, -1)
    ).shape == (1, 10)
    assert isotonic_regression(
        np.arange(12).reshape(3, 4), sample_weight=np.arange(12).reshape(1, 1, 3, 4)
    ).shape == (1, 1, 3, 4)

    # 1-dim explicit unique covariate
    assert isotonic_regression(
        np.arange(10), np.arange(10), sample_weight=1.0
    ).shape == (10,)
    assert isotonic_regression(
        np.arange(10), np.arange(10), sample_weight=np.arange(10)
    ).shape == (10,)
    # waiting for https://github.com/PyO3/rust-numpy/pull/496 assert isotonic_regression(np.arange(10), np.arange(10), sample_weight=np.arange(10).reshape(-1, 1)).shape == (10, 1)
    assert isotonic_regression(
        np.arange(10), np.arange(10), sample_weight=np.arange(10).reshape(1, -1)
    ).shape == (1, 10)
    assert isotonic_regression(
        np.arange(12).reshape(3, 4),
        np.arange(12).reshape(3, 4),
        sample_weight=np.arange(12).reshape(1, 1, 3, 4),
    ).shape == (1, 1, 3, 4)

    # 1-dim explicit non-unique covariate
    assert isotonic_regression(np.arange(10), np.ones(10), sample_weight=1.0).shape == (
        1,
    )
    assert isotonic_regression(
        np.arange(10), np.ones(10), sample_weight=np.arange(10)
    ).shape == (1,)
    # waiting for https://github.com/PyO3/rust-numpy/pull/496 assert isotonic_regression(np.arange(10), np.ones(10), sample_weight=np.arange(10).reshape(-1, 1)).shape == (10, 1)
    assert isotonic_regression(
        np.arange(10), np.ones(10), sample_weight=np.arange(10).reshape(1, -1)
    ).shape == (1, 1)
    assert isotonic_regression(
        np.arange(12).reshape(3, 4),
        np.ones(12).reshape(3, 4),
        sample_weight=np.arange(12).reshape(1, 1, 3, 4),
    ).shape == (1, 1, 3, 1)

    with pytest.raises(Exception):
        isotonic_regression(
            np.arange(12).reshape(3, 4),
            np.stack([np.arange(4), np.ones(4), np.arange(4)]),
            sample_weight=np.arange(12).reshape(1, 1, 3, 4),
        )

    # multidim explicit unique covariate
    covariate = np.tile(np.arange(10)[:, np.newaxis], (1, 5))
    assert isotonic_regression(np.arange(10), covariate, sample_weight=1.0).shape == (
        10,
    )
    assert isotonic_regression(
        np.arange(10), covariate, sample_weight=np.arange(10) + 1
    ).shape == (10,)
    # waiting for https://github.com/PyO3/rust-numpy/pull/496 assert isotonic_regression(np.arange(10), covariate, sample_weight=np.arange(10).reshape(-1, 1)).shape == (10, 1)
    assert isotonic_regression(
        np.arange(10), covariate, sample_weight=np.arange(10).reshape(1, -1) + 1
    ).shape == (1, 10)

    # multidim explicit non-unique covariate
    covariate = np.ones((10, 2))
    assert isotonic_regression(np.arange(10), covariate, sample_weight=1.0).shape == (
        1,
    )
    assert isotonic_regression(
        np.arange(10), covariate, sample_weight=np.arange(10) + 1
    ).shape == (1,)
    # waiting for https://github.com/PyO3/rust-numpy/pull/496 assert isotonic_regression(np.arange(10), covariate, sample_weight=np.arange(10).reshape(-1, 1) + 1).shape == (1, 1)
    assert isotonic_regression(
        np.arange(10), covariate, sample_weight=np.arange(10).reshape(1, -1) + 1
    ).shape == (1, 1)

    with pytest.raises(Exception):
        isotonic_regression(
            np.arange(12).reshape(3, 4),
            np.tile(np.stack([np.arange(4), np.ones(4), np.arange(4)]), 2),
            sample_weight=np.arange(12).reshape(1, 1, 3, 4),
        )

    # general partial orders
    assert np.allclose(isotonic_regression([1, 2], constraints=[(1, 0)]), [1.5, 1.5])
    assert np.allclose(
        isotonic_regression([[1, 2]], constraints=[(1, 0)]), [[1.5, 1.5]]
    )
    assert np.allclose(
        isotonic_regression([1, 2], sample_weight=[[[2.0]]], constraints=[(1, 0)]),
        [[[1.5, 1.5]]],
    )


@pytest.mark.parametrize("decreasing", [False, True])
@pytest.mark.parametrize("X", [np.arange(4.0), np.tile(np.arange(4.0), (2, 1)).T])
def test_broadcast_regressions_keep_their_position(X, decreasing):
    # An argument of shape (2, 1, 1) is laid out along the first axis, which must not
    # decide the order in which the regressions are written.
    rows = np.random.default_rng(0).normal(size=(3, 4))
    groups = np.array([1.0, 2.0]).reshape(2, 1, 1)
    for y, weight in [(rows, groups), (groups, np.exp(rows))]:
        result = isotonic_regression(y, X, weight, decreasing)
        assert result.shape == (2, 3, 4)
        y, weight = np.broadcast_arrays(y, weight)
        for i, j in np.ndindex(2, 3):
            expected = isotonic_regression(y[i, j], X, weight[i, j], decreasing)
            np.testing.assert_array_equal(result[i, j], expected)


SCHEMES = {
    "index": {},
    "1-D covariate": {"X": [1.0, 2.0, 3.0]},
    "2-D covariate": {"X": [[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]]},
    "constraints": {"constraints": [(0, 1), (1, 2)]},
}


@pytest.mark.parametrize(
    "y, weight, constraints",
    [
        ([3, 4], [1, 0], [(0, 1)]),
        ([3, 4], [0, 1], [(0, 1)]),
        ([1, 5, 2], [1, 0, 1], [(0, 1), (1, 2)]),
        # An isolated observation, and a component that has no weight at all
        ([1, 5, 2], [1, 0, 1], [(0, 2)]),
        ([1, 5, 2, 4], [1, 0, 1, 0], [(0, 2), (1, 3)]),
        # 0 lies below 1, which must stay above 2, and below 3
        ([0, 0, 1, 5], [0, 0, 1, 1], [(0, 1), (0, 3), (2, 1)]),
        ([1, 2], [1, 0], np.empty((0, 2), dtype=int)),
    ],
)
@pytest.mark.parametrize("decreasing", [False, True])
def test_zero_weights_with_constraints(y, weight, constraints, decreasing):
    y, weight = np.array(y, dtype=float), np.array(weight, dtype=float)
    fit = isotonic_regression(
        y, sample_weight=weight, constraints=constraints, decreasing=decreasing
    )
    for i, j in constraints:
        assert fit[i] >= fit[j] if decreasing else fit[i] <= fit[j]

    # The other observations are fitted as if those without weight were tiny
    reference = isotonic_regression(
        y,
        sample_weight=np.maximum(weight, 1e-12),
        constraints=constraints,
        decreasing=decreasing,
    )
    positive = weight > 0
    np.testing.assert_allclose(fit[positive], reference[positive], atol=1e-9)


@pytest.mark.parametrize("scheme", SCHEMES.values(), ids=SCHEMES)
@pytest.mark.parametrize(
    "weight", [[[1, 1, 1], [0, 0, 0]], [[1], [0]]], ids=["full", "broadcast"]
)
def test_every_regression_needs_a_positive_weight(scheme, weight):
    with pytest.raises(ValueError, match="at least one positive value"):
        isotonic_regression([1, 3, 2], sample_weight=weight, **scheme)


@pytest.mark.parametrize("decreasing", [False, True])
@pytest.mark.parametrize(
    "weight", [[1, 0, 1, 1], [0, 1, 1, 1], [1, 1, 1, 0], [0, 0, 1, 0], [1, 0, 0, 1]]
)
def test_zero_weight_covariates_are_kept(weight, decreasing):
    y, x = [3, 5, 1, 2], np.array([1, 2, 4, 3])
    expected = isotonic_regression(y, x, weight, decreasing)
    assert expected.shape == (4,)
    chain = np.stack([x, x], axis=1)
    np.testing.assert_allclose(
        isotonic_regression(y, chain, weight, decreasing), expected
    )
    stacked = isotonic_regression(y, chain, [weight, [1, 1, 1, 1]], decreasing)
    np.testing.assert_allclose(stacked[0], expected)


def test_zero_weight_covariate_in_a_partial_order():
    # The rows without weight, (0, 0), (1, 1) and (2, 0), take the lowest fitted value
    # if they are above no fitted row and the highest one below them otherwise.
    X = [[0, 0], [0, 1], [1, 0], [1, 1], [2, 0], [2, 2], [2, 2]]
    y = [9, 1, 2, -9, 9, 5, 9]
    weight = [0, 1, 1, 0, 0, 1, 0]
    np.testing.assert_array_equal(isotonic_regression(y, X, weight), [1, 1, 2, 2, 2, 5])
    np.testing.assert_array_equal(
        isotonic_regression(np.negative(y), X, weight, decreasing=True),
        [-1, -1, -2, -2, -2, -5],
    )


@pytest.mark.parametrize(
    "y, order, expected_shape",
    [
        (np.empty(0), {}, (0,)),
        (np.empty(0), {"X": np.empty(0)}, (0,)),
        (np.empty(0), {"X": np.empty((0, 3))}, (0,)),
        (np.empty(0), {"constraints": np.empty((0, 2), dtype=int)}, (0,)),
        (np.empty((3, 0)), {}, (3, 0)),
        (np.empty((3, 0)), {"X": np.empty(0)}, (3, 0)),
        (np.empty((2, 0)), {"X": np.empty((0, 2))}, (2, 0)),
        (np.empty((3, 0)), {"constraints": np.empty((0, 2), dtype=int)}, (3, 0)),
    ],
)
def test_empty_input_gives_empty_output(y, order, expected_shape):
    assert isotonic_regression(y, **order).shape == expected_shape


@pytest.mark.parametrize("weight", [None, 2.0])
@pytest.mark.parametrize("order", [{}, {"X": 1.0}, {"constraints": np.empty((0, 2))}])
def test_scalars_are_a_single_observation(order, weight):
    result = isotonic_regression(3.0, sample_weight=weight, **order)
    np.testing.assert_array_equal(result, [3.0], strict=True)


@pytest.mark.parametrize("scheme", SCHEMES.values(), ids=SCHEMES)
@pytest.mark.parametrize(
    "y", [[np.inf, -np.inf, 1], [1, np.inf, -np.inf], [1, np.inf, 2], [-np.inf, 0, 1]]
)
def test_infinite_responses_are_rejected(scheme, y):
    with pytest.raises(ValueError, match="y must contain only finite values"):
        isotonic_regression(y, **scheme)


def test_infinite_covariates_are_ordered():
    np.testing.assert_array_equal(
        isotonic_regression([3, 1, 2], X=[np.inf, -np.inf, 0]), [1, 2, 3]
    )


@pytest.mark.parametrize(
    "constraints, message",
    [
        ([(0.9, 1.9)], "0.9"),
        ([(-0.5, 1)], "-0.5"),
        (np.array([(np.nan, 1)]), "NaN"),
        (np.array([(0, np.inf)]), "inf"),
        ([("0", "1")], "integer"),
        ([(True, False)], "integer"),
        ([(-1, 0)], r"\(-1, 0\) is out of bounds"),
        (np.array([(-1, 0)]), r"\(-1, 0\) is out of bounds"),
        (np.array([(-1.0, 0.0)]), r"\(-1, 0\) is out of bounds"),
    ],
)
def test_invalid_constraint_indices_are_rejected(constraints, message):
    with pytest.raises(ValueError, match=message):
        isotonic_regression([3, 2, 1], constraints=constraints)


@pytest.mark.parametrize("constraints", [[0, 1], 0, [(0, 1, 2)], [[(0, 1)]]])
def test_constraints_of_the_wrong_shape_are_rejected(constraints):
    with pytest.raises(ValueError, match=r"constraints must be of dimension \(m, 2\)"):
        isotonic_regression([3, 2, 1], constraints=constraints)


@pytest.mark.parametrize(
    "constraints, expected",
    [
        ([(0, 1)], [2.5, 2.5, 1]),
        ([(0.0, 1.0)], [2.5, 2.5, 1]),
        (np.array([(0, 1)], dtype=np.uint8), [2.5, 2.5, 1]),
        (np.array([(0, 1)], dtype=object), [2.5, 2.5, 1]),
        (np.empty((0, 2)), [3, 2, 1]),
        (np.empty((0, 2), dtype=bool), [3, 2, 1]),
    ],
)
def test_valid_constraint_indices(constraints, expected):
    np.testing.assert_array_equal(
        isotonic_regression([3, 2, 1], constraints=constraints), expected
    )


@pytest.mark.parametrize(
    "order", [{"constraints": [(0, 1)]}, {"X": np.repeat(np.arange(8193.0), 2)}]
)
def test_too_many_partially_ordered_points(order):
    if "X" in order:
        order = {"X": order["X"].reshape(-1, 2)}
    with pytest.raises(ValueError, match="at most 8192 distinct points, got 8193"):
        isotonic_regression(np.zeros(8193), **order)
