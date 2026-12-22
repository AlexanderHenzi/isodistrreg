use crate::park::ParkFitResult;
use isodistrreg::functionals::Average;
use isodistrreg::partial_order::{
    CovariateGroups, MAX_LOWER_SET_NODES, OrderingInfo, PredictionWorkspace, QualityIndicators,
    derive_transitive_reduction, preprocess_uncensored,
};
use isodistrreg::routines::{argsort_indices_unstable_by, lexicographic_cmp};
use isodistrreg::{CovariateInterpolator, Observation, ResponseCoordinate};
use isodistrreg::{Decreasing, Direction, Increasing, StochasticOrder};
use isodistrreg::{Error, quantile};
use isodistrreg::{
    Float, IsotonicDistributionalRegressionFit, NoProgress, ProgressTracker, subagging,
};
use isodistrreg::{partial_order, total_order};
use itertools::EitherOrBoth::{Both, Left, Right};
use itertools::{Either, EitherOrBoth, izip};
use kdam::{Bar, BarExt, tqdm};
use numpy::ndarray::{
    Array, Array2, ArrayD, ArrayView, ArrayView1, ArrayView2, ArrayViewD, ArrayViewMut1, Axis,
    Dimension, Zip,
};
use numpy::ndarray::{Ix1, Ix2};
use numpy::{
    Element, IntoPyArray, IxDyn, PyArray, PyArray1, PyArray2, PyArrayDescr, PyArrayDescrMethods,
    PyArrayDyn, PyArrayMethods, PyReadonlyArray, PyReadonlyArrayDyn, PyUntypedArray,
    PyUntypedArrayMethods, dtype,
};
use pyo3::basic::CompareOp;
use pyo3::exceptions::{PyException, PyTypeError, PyValueError};
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBytes, PyTuple, PyType};
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::mem;
use std::ops::Deref;
use std::sync::Mutex;

/// Isotonic distributional regression (IDR) model.
///
/// Fits a nonparametric distributional regression model that predicts full
/// conditional distributions (not just means) of a response variable given
/// numeric or ordinal covariates, under the assumption that the response
/// distribution increases stochastically with the covariates.
///
/// The model is fitted by calling the constructor:
///
///     model = IDR(y, X)
///
/// For univariate covariates, a total order is used. For multivariate
/// covariates, a partial (componentwise) order is used by default.
///
/// The fitted model supports prediction of conditional means, full CDFs,
/// CDF values at specific thresholds, and quantiles.
///
/// Parameters
/// ----------
/// y : array_like, shape (n,)
///     Response values (observations). A right-censored outcome may also be
///     passed as a structured array with two fields, a boolean event
///     indicator and a numeric time, in either order and under any names —
///     ``[("time", "f8"), ("event", "?")]`` or the scikit-survival
///     convention ``[("event", "?"), ("time", "f8")]``. The fields are
///     told apart by dtype; ``y_observed`` must then be omitted.
/// X : array_like, shape (n,) or (n, d)
///     Covariate values. A 1-D array is treated as a single covariate
///     with a total order. A 2-D array with d > 1 columns uses a partial
///     (componentwise) order by default.
/// y_observed : array_like, shape (n,), optional
///     If given, indicates right-censored observations (True = observed,
///     False = censored). Must be a boolean array or a numeric array
///     containing only 0 and 1; any other value is rejected rather than
///     read as an event. If not provided, interpreted as all observed,
///     unless ``y`` is a structured array carrying its own indicator.
/// sample_weight : array_like, shape (n,), optional
///     Non-negative observation weights. Weights are processed in single
///     precision; it is up to the caller to avoid extreme imbalance (as a
///     rule of thumb, no weight below ~1e-7 of the total weight).
/// X_order : list of (str, list of int), optional
///     Specifies the partial order on the covariate space. Each entry is
///     a tuple ``(kind, column_indices)`` where *kind* is one of
///     ``"comp"`` (componentwise), ``"sd"`` (stochastic dominance), or
///     ``"icx"`` (increasing convex). Intended for multivariate
///     covariates; note that supplying it selects the partial-order
///     solver even when the covariates are univariate.
/// y_order : str, optional
///     Stochastic order on the response: ``"sd"`` for stochastic dominance
///     (default) or ``"hazard"`` for hazard rate order.
/// decreasing : bool, optional
///     If True, fit a decreasing (antitone) model instead of an
///     increasing (isotone) one. Default is False.
/// subsamples : int, optional
///     Number of (su)bagging iterations. When set, the model is fitted on
///     random subsamples and the results are averaged.
/// subsample_size : int or float, optional
///     Size of each subsample. An int is an absolute count; a float in
///     (0, 1] is a fraction of the training set. Observations with weight
///     zero are never drawn and do not count. Defaults to half the
///     training set when sampling without replacement (subagging) and to
///     the full training set size when ``replace=True`` (the classic
///     bootstrap). The full size without replacement would reproduce the
///     plain fit and is rejected when ``subsamples > 1``.
/// replace : bool, optional
///     If True, sample with replacement (bootstrap). Default is False.
/// settings : dict, optional
///     Solver settings. For multivariate covariates this may contain an
///     ``"solver_settings"`` dict with keys ``"verbose"`` (bool),
///     ``"eps_abs"`` (float), ``"eps_rel"`` (float), ``"max_iter"``
///     (int). Univariate covariates currently have no tunable knobs, and
///     ``"solver_settings"`` is rejected for them unless ``X_order`` is
///     given.
/// seed : int, optional
///     Random seed for reproducibility. Only relevant when (su)bagging is
///     active (i.e. when ``subsamples`` is set).
/// n_jobs : int, optional
///     Number of worker threads used to fit the individual subsamples in
///     parallel. Only relevant when (su)bagging is active. Default is 1
///     (serial execution).
/// progress : bool, optional
///     If True, display a progress bar while fitting. Default is False.
///     In Jupyter notebooks the bar renders as an ipywidget if the
///     ``ipywidgets`` package is installed; otherwise, and in terminals, it
///     renders as a tqdm-style ANSI bar on stderr.
///
/// Raises
/// ------
/// ValueError
///     If inputs have incompatible shapes or invalid values.
#[allow(clippy::upper_case_acronyms)]
// Frozen: a fit never changes once built, so threads can share one without locking, and
// the zero-copy `X`/`thresholds` arrays can borrow its buffers (see `readonly_view`).
#[pyclass(module = "isodistrreg._core", frozen)]
struct IDR {
    inner: FitImpl,
}

/// Runtime-dispatch wrapper over the four `(X, Y) ∈ {f32, f64}²` combinations.
///
/// The pyclass `IDR` holds one of these; per-method dispatch goes through the
/// `dispatch_dtype!` macro. The variant *is* the dtype tag — `.X` and `.thresholds`
/// return arrays whose dtype matches the variant. No internal `as f64` upcast at fit
/// time; f32 inputs stay in f32 storage throughout.
#[derive(Deserialize, Serialize)]
enum FitImpl {
    F32F32(Fit<f32, f32>),
    F32F64(Fit<f32, f64>),
    F64F32(Fit<f64, f32>),
    F64F64(Fit<f64, f64>),
}

/// Generic over `(X, Y)` — the covariate and threshold precisions. The four concrete
/// monomorphizations live in `FitImpl`'s variants. Pure Rust; no PyO3 coupling.
#[derive(Deserialize, Serialize)]
#[serde(bound(
    serialize = "X: Serialize, Y: Serialize",
    deserialize = "X: Deserialize<'de>, Y: Deserialize<'de>"
))]
enum Fit<X: Float, Y: Float> {
    Partial {
        fit: subagging::Fit<partial_order::Fit<X, Y>>,
        /// The covariates were 1-D: their arrays have no axis for the covariate dimension.
        squeeze: bool,
    },
    Total {
        fit: subagging::Fit<total_order::Fit<X, Y>>,
        squeeze: bool,
    },
}

/// Dispatch a method body across all four `FitImpl` variants. Inside the body, `$fit`
/// binds to `&Fit<X, Y>` for the corresponding precision combo. The body must type-check
/// generically over `<X: Float, Y: Float>` — calling generic helpers is the common case.
macro_rules! dispatch_dtype {
    ($impl:expr, $fit:ident => $body:expr) => {
        match $impl {
            FitImpl::F32F32($fit) => $body,
            FitImpl::F32F64($fit) => $body,
            FitImpl::F64F32($fit) => $body,
            FitImpl::F64F64($fit) => $body,
        }
    };
}

/// Whether an array's dtype is f32, in either byte order (otherwise treat as f64).
/// Used to pick the FitImpl variant at fit / from_cdfs time.
#[derive(Copy, Clone, Debug)]
enum InputDtype {
    F32,
    F64,
}

fn detect_input_dtype(array: &Bound<'_, PyUntypedArray>) -> InputDtype {
    let dtype = array.dtype();
    if dtype.kind() == b'f' && dtype.itemsize() == 4 {
        InputDtype::F32
    } else {
        InputDtype::F64
    }
}

/// Cast an f64 array down to the model's covariate precision. For X=f64 this is the
/// identity; for X=f32 each element is narrowed via `<X as NumCast>::from`. Used at the
/// API boundary of prediction methods so users can keep passing f64-valued arrays.
fn cast_to_x<X: Float>(arr: ArrayViewD<'_, f64>) -> ArrayD<X> {
    arr.map(|&c| num_traits::NumCast::from(c).unwrap())
}

/// The covariates of a prediction, in the model's precision. A partial-order model takes them
/// as rows, so those of a squeezed one get an axis of length 1.
fn prediction_covariates<X: Float, Y: Float>(
    fit: &Fit<X, Y>,
    arr: ArrayViewD<'_, f64>,
) -> ArrayD<X> {
    let cov = cast_to_x(arr);
    match fit {
        Fit::Partial { squeeze: true, .. } => {
            let last = Axis(cov.ndim());
            cov.insert_axis(last)
        }
        _ => cov,
    }
}

/// Reject NaN in prediction-time inputs. The core's prediction routines assume
/// comparable values: NaN either panics (`partial_cmp().unwrap()` in the univariate
/// searches) or is silently treated as incomparable (multivariate), yielding the
/// climatological CDF without warning.
fn ensure_no_nan<D: Dimension>(name: &str, arr: &ArrayView<'_, f64, D>) -> PyResult<()> {
    if arr.iter().any(|v| v.is_nan()) {
        return Err(PyValueError::new_err(format!(
            "{name} must not contain NaN values"
        )));
    }
    Ok(())
}

/// Reject unsorted grid inputs. `predict_grid` scans forward only; unsorted input
/// silently produces wrong CDF values rather than an error.
fn ensure_sorted(name: &str, arr: &ArrayView1<'_, f64>) -> PyResult<()> {
    if arr.windows(2).into_iter().any(|w| w[0] > w[1]) {
        return Err(PyValueError::new_err(format!(
            "{name} must be sorted in non-decreasing order"
        )));
    }
    Ok(())
}

/// Body of `predict` (mean). Generic over the inner `Fit<X, Y>`. Returns an `ArrayD<Y>` —
/// the output dtype matches the model's response precision. The inner trapezoidal sum is
/// already accumulated in f64 inside `Fit::mean` and narrowed to `Y` at the return, so
/// f32-storage models keep f64-quality accumulation but expose an f32 result.
fn predict_of<X: Float, Y: Float>(
    fit: &Fit<X, Y>,
    cov_f64: ArrayViewD<'_, f64>,
) -> Result<ArrayD<Y>, Error> {
    let cov = prediction_covariates(fit, cov_f64);
    match (fit, cov.shape()) {
        (Fit::Total { fit, squeeze: true }, _) => Ok(cov.map(|&c| fit.mean(c))),
        (
            Fit::Total {
                fit,
                squeeze: false,
            },
            &[.., 1],
        ) => {
            let (_, out_shape) = cov.shape().split_last().unwrap();
            let result = cov.iter().map(|&c| fit.mean(c)).collect();
            Ok(ArrayD::from_shape_vec(IxDyn(out_shape), result).unwrap())
        }
        (Fit::Partial { fit, .. }, shape)
            if shape.last() == Some(&fit.covariate_groups.dimension) =>
        {
            let (_, out_shape) = shape.split_last().unwrap();
            let result = cov
                .rows()
                .into_iter()
                .map(|row| fit.mean(&row_major(row)))
                .collect();
            Ok(ArrayD::from_shape_vec(IxDyn(out_shape), result).unwrap())
        }
        (Fit::Total { squeeze: false, .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., 1)",
        }),
        (Fit::Partial { .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., d)",
        }),
    }
}

/// Body of `cdf`. Output is f32 (matches CDF storage precision).
fn cdf_of<X: Float, Y: Float>(
    fit: &Fit<X, Y>,
    cov_f64: ArrayViewD<'_, f64>,
) -> Result<ArrayD<f32>, Error> {
    let cov = prediction_covariates(fit, cov_f64);
    let in_shape = cov.shape().to_vec();
    match (fit, cov.shape()) {
        (Fit::Total { fit, squeeze: true }, _) => {
            let mut out_shape = in_shape.clone();
            out_shape.push(fit.n_threshold());
            let result = cov.iter().flat_map(|&c| fit.cdf(c)).collect();
            Ok(ArrayD::from_shape_vec(IxDyn(&out_shape), result).unwrap())
        }
        (
            Fit::Total {
                fit,
                squeeze: false,
            },
            &[.., 1],
        ) => {
            let (_, base) = in_shape.split_last().unwrap();
            let mut out_shape = base.to_vec();
            out_shape.push(fit.n_threshold());
            let result = cov.iter().flat_map(|&c| fit.cdf(c)).collect();
            Ok(ArrayD::from_shape_vec(IxDyn(&out_shape), result).unwrap())
        }
        (Fit::Partial { fit, .. }, shape)
            if shape.last() == Some(&fit.covariate_groups.dimension) =>
        {
            let (_, base) = in_shape.split_last().unwrap();
            let mut out_shape = base.to_vec();
            out_shape.push(fit.n_threshold());
            let mut result = Vec::with_capacity(out_shape.iter().product());
            for row in cov.rows() {
                result.extend(fit.cdf(&row_major(row)));
            }
            Ok(ArrayD::from_shape_vec(IxDyn(&out_shape), result).unwrap())
        }
        (Fit::Total { squeeze: false, .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., 1)",
        }),
        (Fit::Partial { .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., d)",
        }),
    }
}

/// Body of `cdf_at`. Like `cdf`, but evaluates at user-supplied response values rather
/// than the training grid.
fn cdf_at_of<X: Float, Y: Float>(
    fit: &Fit<X, Y>,
    cov_f64: ArrayViewD<'_, f64>,
    thr_f64: ArrayViewD<'_, f64>,
) -> Result<ArrayD<f32>, Error> {
    let cov = prediction_covariates(fit, cov_f64);
    let thr = thr_f64.map(|&t| num_traits::NumCast::from(t).unwrap());

    fn execute<I: CovariateInterpolator>(
        cov_interpolated: ArrayD<I>,
        thr_coords: ArrayD<ResponseCoordinate>,
    ) -> Result<ArrayD<f32>, Error> {
        let broadcasted = broadcast(cov_interpolated.shape(), thr_coords.shape())?;
        let mut output = ArrayD::zeros(IxDyn(&broadcasted));
        Zip::from(&mut output)
            .and_broadcast(&cov_interpolated)
            .and_broadcast(&thr_coords)
            .for_each(|out, c, &t| {
                *out = c.interpolate(t);
            });
        Ok(output)
    }

    match (fit, cov.shape()) {
        (Fit::Total { fit, squeeze: true }, _) => {
            let cov_coords = cov.map(|&c| fit.interpolate_covariate(c));
            let thr_coords = thr.map(|&t| fit.get_response_coordinate(t));
            execute(cov_coords, thr_coords)
        }
        (
            Fit::Total {
                fit,
                squeeze: false,
            },
            &[.., 1],
        ) => {
            let (_, without_last) = cov.shape().split_last().unwrap();
            let flat: Vec<_> = cov.iter().map(|&c| fit.interpolate_covariate(c)).collect();
            let cov_coords = ArrayD::from_shape_vec(IxDyn(without_last), flat).unwrap();
            let thr_coords = thr.map(|&t| fit.get_response_coordinate(t));
            execute(cov_coords, thr_coords)
        }
        (Fit::Partial { fit, .. }, shape)
            if shape.last() == Some(&fit.covariate_groups.dimension) =>
        {
            let (_, without_last) = cov.shape().split_last().unwrap();
            let mut workspace = PredictionWorkspace::new();
            let flat: Vec<_> = cov
                .rows()
                .into_iter()
                .map(|c| fit.interpolate_covariate_with_workspace(&row_major(c), &mut workspace))
                .collect();
            let cov_coords = ArrayD::from_shape_vec(IxDyn(without_last), flat).unwrap();
            let thr_coords = thr.map(|&t| fit.get_response_coordinate(t));
            execute(cov_coords, thr_coords)
        }
        (Fit::Total { squeeze: false, .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., 1)",
        }),
        (Fit::Partial { .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., d)",
        }),
    }
}

/// Convert covariates and their CDFs to what the partial-order model stores: covariates that
/// compare componentwise, whatever their groups' orders are, sorted and without duplicates.
fn unify_covariates<X: Float>(
    covariates: &[X],
    cdfs: &[f32],
    n_thresholds: usize,
    covariate_groups: &CovariateGroups,
) -> PyResult<(Vec<X>, Vec<f32>)> {
    // As a fit does it. The observations come back sorted by their response, for which their
    // row number stands in, so `x_indices` tells where each row went.
    let n = covariates.len() / covariate_groups.dimension;
    let rows: Vec<f64> = (0..n).map(|row| row as f64).collect();
    let context = preprocess_uncensored(covariates, &rows, &vec![1.0; n], covariate_groups);

    let mut unified_cdfs = vec![0.0; context.n_covariate() * n_thresholds];
    let mut filled = vec![false; context.n_covariate()];
    for (row, &index) in context.x_indices.iter().enumerate() {
        let cdf = &cdfs[row * n_thresholds..][..n_thresholds];
        let unified = &mut unified_cdfs[index * n_thresholds..][..n_thresholds];
        if !mem::replace(&mut filled[index], true) {
            unified.copy_from_slice(cdf);
        } else if unified != cdf {
            return Err(PyValueError::new_err(
                "covariates that are equivalent under X_order must have the same CDF",
            ));
        }
    }
    Ok((context.x, unified_cdfs))
}

/// Generic body of `from_cdfs`. One shape, four monomorphizations dispatched by
/// `IDR::from_cdfs` based on the user's detected covariate/threshold dtype combo.
fn from_cdfs_typed<X: Float + Element, Y: Float + Element>(
    cdfs: AlignedArray2<f32>,
    x: Bound<'_, PyUntypedArray>,
    y: Bound<'_, PyUntypedArray>,
    global_cdf: Option<AlignedArray1<f32>>,
    decreasing: bool,
    x_order: Option<Vec<(String, Vec<usize>)>>,
) -> PyResult<Fit<X, Y>> {
    let x: AlignedArrayDyn<X> = x.extract()?;
    let y: AlignedArray1<Y> = y.extract()?;
    let covariates = parse_covariates(&x)?;

    let cdfs_array = cdfs.as_array();
    let thresholds_array = y.as_array();
    let n_cdfs_rows = cdfs_array.shape()[0];
    let n_cdfs_cols = cdfs_array.shape()[1];
    let n_thresh = thresholds_array.len();

    if n_cdfs_rows != covariates.n {
        let n = covariates.n;
        return Err(PyValueError::new_err(format!(
            "Number of CDF rows ({n_cdfs_rows}) must match number of covariates ({n})"
        )));
    }
    if n_cdfs_cols != n_thresh {
        return Err(PyValueError::new_err(format!(
            "Number of CDF columns ({n_cdfs_cols}) must match number of thresholds ({n_thresh})"
        )));
    }

    let thresholds_vec: Vec<Y> = thresholds_array.iter().copied().collect();
    // The order checks below compare neighbours, so they can miss a NaN, on which the
    // prediction routines panic. A fit rejects infinite values as well.
    if !covariates.slice.iter().all(|v| v.is_finite()) {
        return Err(PyValueError::new_err("Covariates must be finite"));
    }
    if !thresholds_vec.iter().all(|v| v.is_finite()) {
        return Err(PyValueError::new_err("Thresholds must be finite"));
    }
    if !thresholds_vec.windows(2).all(|w| w[0] < w[1]) {
        return Err(PyValueError::new_err(
            "Thresholds must be sorted in strictly increasing order",
        ));
    }
    for (left, right) in covariates
        .slice
        .chunks_exact(covariates.dimension)
        .zip(covariates.slice.chunks_exact(covariates.dimension).skip(1))
    {
        if lexicographic_cmp(left, right) != Ordering::Less {
            return Err(PyValueError::new_err(
                "Covariates must be sorted in strictly increasing lexicographic order and contain no duplicates",
            ));
        }
    }
    // The prediction routines assume valid CDF rows: NaN panics in the quantile
    // search and out-of-range or non-monotone values silently produce garbage
    // quantiles and means.
    for row in cdfs_array.rows() {
        let mut prev = 0.0f32;
        for &v in row {
            if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                return Err(PyValueError::new_err(
                    "CDF values must be finite and within [0, 1]",
                ));
            }
            if v < prev {
                return Err(PyValueError::new_err("each CDF row must be non-decreasing"));
            }
            prev = v;
        }
    }

    let cdfs_flat: Vec<f32> = cdfs_array.iter().copied().collect();
    let covariate_order = parse_covariate_order(x_order, covariates.dimension)?;
    let covariates_owned = covariates.slice.into_owned();

    match (covariates.dimension, covariate_order) {
        (0, _) => unreachable!(),
        (1, None) => {
            let subagging_covariates = covariates_owned.clone();
            let inner_fit = total_order::Fit {
                increasing: !decreasing,
                cdfs: cdfs_flat,
                covariates: covariates_owned,
                thresholds: thresholds_vec.clone(),
                quality_indicators: total_order::QualityIndicators {
                    // `epsilon` is set by `weight_noise_floor(n_total)` at fit time; for
                    // reconstructed fits `n_total` is unknown, so we follow the same
                    // convention as `precision`/`convergence_fraction` (NaN).
                    epsilon: f64::NAN,
                },
            };
            let subagging_fit = subagging::Fit::from_parts(
                inner_fit,
                subagging_covariates,
                thresholds_vec,
                Increasing,
            );
            Ok(Fit::Total {
                fit: subagging_fit,
                squeeze: covariates.squeeze,
            })
        }
        (dimension, covariate_order) => {
            let covariate_groups =
                covariate_order.unwrap_or_else(|| CovariateGroups::empty(dimension));
            let (unified_covariates, unified_cdfs) =
                unify_covariates(&covariates_owned, &cdfs_flat, n_thresh, &covariate_groups)?;
            let n_unified = unified_covariates.len() / dimension;
            let edges = derive_transitive_reduction(&unified_covariates, n_unified, dimension);
            let ordering_info = OrderingInfo::from_edges(edges, n_unified);

            let global_cdf_vec: Vec<f32> = if let Some(gcdf) = global_cdf {
                let gcdf_array = gcdf.as_array();
                if gcdf_array.len() != n_thresh {
                    return Err(PyValueError::new_err(format!(
                        "global_cdf length ({}) must match number of thresholds ({n_thresh})",
                        gcdf_array.len(),
                    )));
                }
                let mut prev = 0.0f32;
                for &v in gcdf_array.iter() {
                    if !v.is_finite() || !(0.0..=1.0).contains(&v) || v < prev {
                        return Err(PyValueError::new_err(
                            "global_cdf must be a non-decreasing CDF with values in [0, 1]",
                        ));
                    }
                    prev = v;
                }
                gcdf_array.iter().copied().collect()
            } else {
                // Unweighted average of per-covariate CDFs; accumulate in f64, downcast.
                let mut avg = vec![0.0f64; n_thresh];
                for i in 0..covariates.n {
                    for j in 0..n_thresh {
                        avg[j] += cdfs_flat[i * n_thresh + j] as f64;
                    }
                }
                let denom = covariates.n as f64;
                avg.into_iter().map(|v| (v / denom) as f32).collect()
            };

            let inner_fit = partial_order::Fit {
                increasing: !decreasing,
                cdfs: unified_cdfs,
                global_cdf: global_cdf_vec,
                covariate_groups: covariate_groups.clone(),
                covariates: unified_covariates,
                ordering_info,
                thresholds: thresholds_vec.clone(),
                quality_indicators: QualityIndicators {
                    precision: f64::NAN,
                    convergence_fraction: f64::NAN,
                },
            };
            let subagging_fit = subagging::Fit::from_parts(
                inner_fit,
                covariates_owned,
                thresholds_vec,
                covariate_groups,
            );
            Ok(Fit::Partial {
                fit: subagging_fit,
                squeeze: covariates.squeeze,
            })
        }
    }
}

/// Expose `view`, which borrows from the fit inside `owner`, as a read-only NumPy array
/// without copying.
#[allow(unsafe_code)]
fn readonly_view<'py, T: Element, D: Dimension>(
    view: ArrayView<'_, T, D>,
    owner: &Bound<'py, IDR>,
) -> PyResult<Bound<'py, PyUntypedArray>> {
    // SAFETY: the data lives inside `owner`, and `IDR` is frozen, so Rust never mutates or
    // reallocates it. `owner` becomes the array's base, so Python keeps it alive as long as
    // the array. Python cannot write through the array either: it is made read-only below,
    // before Python sees it, and NumPy refuses to make it writeable again, as it does not
    // own its data and its base exports no writeable buffer.
    let array = unsafe { PyArray::borrow_from_array(&view, owner.clone().into_any()) };
    // NumPy's own flag, not rust-numpy's `make_nonwriteable`: that takes an exclusive borrow
    // in a process-wide tracker, and panics with `AlreadyBorrowed` while another thread
    // holds a borrow of the same data, be it a method running on `fit.X` or, on
    // free-threaded Python, another read of `X`.
    let py = owner.py();
    array
        .getattr(intern!(py, "flags"))?
        .setattr(intern!(py, "writeable"), false)?;
    Ok(array.as_untyped().clone())
}

/// The covariates of a fit, in the user's input dtype.
fn x_view<'py, X: Float + Element, Y: Float>(
    fit: &Fit<X, Y>,
    this: &Bound<'py, IDR>,
) -> PyResult<Bound<'py, PyUntypedArray>> {
    let view = match fit {
        Fit::Partial { fit, squeeze: true } => ArrayView1::from(&fit.covariates).into_dyn(),
        Fit::Partial {
            fit,
            squeeze: false,
        } => {
            let d = fit.covariate_groups.dimension;
            let n = fit.covariates.len() / d;
            ArrayView2::from_shape((n, d), &fit.covariates)
                .unwrap()
                .into_dyn()
        }
        Fit::Total { fit, squeeze: true } => ArrayView1::from(&fit.covariates).into_dyn(),
        Fit::Total {
            fit,
            squeeze: false,
        } => ArrayView2::from_shape((fit.covariates.len(), 1), &fit.covariates)
            .unwrap()
            .into_dyn(),
    };
    readonly_view(view, this)
}

/// The response thresholds of a fit, in the user's input dtype.
fn thresholds_view<'py, X: Float, Y: Float + Element>(
    fit: &Fit<X, Y>,
    this: &Bound<'py, IDR>,
) -> PyResult<Bound<'py, PyUntypedArray>> {
    let thresholds: &[Y] = match fit {
        Fit::Partial { fit, .. } => &fit.thresholds,
        Fit::Total { fit, .. } => &fit.thresholds,
    };
    readonly_view(ArrayView1::from(thresholds), this)
}

/// Body of `quantile`. Returns an f64 array (consistent with the existing Python API).
fn quantile_of<X: Float, Y: Float>(
    fit: &Fit<X, Y>,
    cov_f64: ArrayViewD<'_, f64>,
    prb: ArrayViewD<'_, f64>,
    upper: bool,
) -> Result<ArrayD<f64>, Error> {
    let cov = prediction_covariates(fit, cov_f64);

    fn execute<Y: Float, I: CovariateInterpolator>(
        cov_interpolated: ArrayD<I>,
        prb: ArrayViewD<'_, f64>,
        upper: bool,
        thresholds: &[Y],
    ) -> Result<ArrayD<f64>, Error> {
        let broadcasted = broadcast(cov_interpolated.shape(), prb.shape())?;
        let mut output = ArrayD::zeros(IxDyn(&broadcasted));
        Zip::from(&mut output)
            .and_broadcast(&cov_interpolated)
            .and_broadcast(&prb)
            .for_each(|out, c, &p| {
                *out = quantile(c, p as f32, upper, thresholds).to_f64().unwrap();
            });
        Ok(output)
    }

    match (fit, cov.shape()) {
        (Fit::Total { fit, squeeze: true }, _) => {
            let cov_interpolated = cov.map(|&c| fit.interpolate_covariate(c));
            execute(cov_interpolated, prb, upper, &fit.thresholds)
        }
        (
            Fit::Total {
                fit,
                squeeze: false,
            },
            &[.., 1],
        ) => {
            let (_, without_last) = cov.shape().split_last().unwrap();
            let flat: Vec<_> = cov.iter().map(|&c| fit.interpolate_covariate(c)).collect();
            let cov_interpolated = ArrayD::from_shape_vec(IxDyn(without_last), flat).unwrap();
            execute(cov_interpolated, prb, upper, &fit.thresholds)
        }
        (Fit::Partial { fit, .. }, shape)
            if shape.last() == Some(&fit.covariate_groups.dimension) =>
        {
            let (_, without_last) = cov.shape().split_last().unwrap();
            let mut workspace = PredictionWorkspace::new();
            let flat: Vec<_> = cov
                .rows()
                .into_iter()
                .map(|c| fit.interpolate_covariate_with_workspace(&row_major(c), &mut workspace))
                .collect();
            let cov_interpolated = ArrayD::from_shape_vec(IxDyn(without_last), flat).unwrap();
            execute(cov_interpolated, prb, upper, &fit.thresholds)
        }
        (Fit::Total { squeeze: false, .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., 1)",
        }),
        (Fit::Partial { .. }, shape) => Err(Error::CovariateDimensionMismatch {
            shape: shape.to_vec(),
            message: "expected an argument of shape (..., d)",
        }),
    }
}

/// Generic body of the `fit` constructor — one shape, eight monomorphizations dispatched
/// by `IDR::fit` on the detected `(covariate_dtype, threshold_dtype, weight_dtype)` combo.
/// Trades the old "PyArrayLike<f64, AllowTypeChange>" widening for a typed extract at the
/// user's precision; storage in the returned `Fit<X, Y>` matches the user's input dtype, and
/// weights are passed through at `W` so the kernels narrow once on read (to `f32` for the
/// total-order family, `f64` for the partial-order family).
#[allow(clippy::too_many_arguments)]
fn fit_typed<X: Float + Element, Y: Float + Element, W: Float + Element>(
    py: Python<'_>,
    y: Bound<'_, PyUntypedArray>,
    x: Bound<'_, PyUntypedArray>,
    y_observed: Option<AlignedArray1<bool>>,
    sample_weight: Option<Bound<'_, PyUntypedArray>>,
    x_order: Option<Vec<(String, Vec<usize>)>>,
    response_order: StochasticOrder,
    decreasing: bool,
    subsamples: Option<usize>,
    subsample_size: Option<Either<usize, f64>>,
    replace: bool,
    settings: EitherOrBoth<partial_order::Config, total_order::Config>,
    seed: Option<u64>,
    n_jobs: usize,
    progress_bar: Option<&KdamProgress>,
) -> PyResult<Fit<X, Y>> {
    let y: AlignedArray1<Y> = y.extract()?;
    let x: AlignedArrayDyn<X> = x.extract()?;
    let sample_weight: Option<AlignedArray1<W>> = sample_weight.map(|s| s.extract()).transpose()?;

    let x_parsed = parse_covariates(&x)?;

    if y.is_empty() {
        return Err(PyValueError::new_err("y is empty, need at least some data"));
    }
    let y_parsed = row_major(y.as_array());
    let maybe_observed = y_observed.as_ref().map(|array| row_major(array.as_array()));
    let maybe_weights = sample_weight
        .as_ref()
        .map(|array| row_major(array.as_array()));

    let covariate_order = parse_covariate_order(x_order, x_parsed.dimension)?;

    let progress: &dyn ProgressTracker = match progress_bar {
        Some(pb) => pb,
        None => &NoProgress,
    };

    py.detach(|| {
        let config = subagging::Config::parse(
            subsamples,
            subsample_size,
            replace,
            x_parsed.n,
            seed,
            n_jobs,
        )?;
        match (x_parsed.dimension, covariate_order, settings) {
            (0, _, _) => unreachable!(),
            (1, None, Right(settings) | Both(_, settings)) => subagging::Fit::fit::<W>(
                &x_parsed.slice,
                &y_parsed,
                maybe_observed.as_deref(),
                maybe_weights.as_deref(),
                Increasing,
                response_order,
                decreasing,
                (config, settings),
                progress,
            )
            .map(|fit| Fit::Total {
                fit,
                squeeze: x_parsed.squeeze,
            }),
            // Solver settings do not select the partial-order solver, only an order does.
            (dimension, covariate_groups, Left(settings) | Both(settings, _))
                if dimension > 1 || covariate_groups.is_some() =>
            {
                let order =
                    covariate_groups.unwrap_or_else(|| CovariateGroups::empty(x_parsed.dimension));
                subagging::Fit::fit::<W>(
                    &x_parsed.slice,
                    &y_parsed,
                    maybe_observed.as_deref(),
                    maybe_weights.as_deref(),
                    order,
                    response_order,
                    decreasing,
                    (config, settings),
                    progress,
                )
                .map(|fit| Fit::Partial {
                    fit,
                    squeeze: x_parsed.squeeze,
                })
            }
            _ => Err(Error::CovariateDimensionMismatch {
                shape: if x_parsed.squeeze {
                    vec![x_parsed.n]
                } else {
                    vec![x_parsed.n, x_parsed.dimension]
                },
                message: "found settings which relate to a different covariate dimension",
            }),
        }
    })
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

#[allow(non_snake_case)]
#[pymethods]
impl IDR {
    /// Fit an isotonic distributional regression model (see class documentation).
    #[allow(clippy::too_many_arguments)]
    #[new]
    #[pyo3(
        signature = (
            y,
            X,
            y_observed=None,
            sample_weight=None,
            X_order=None,
            y_order="sd",
            decreasing=false,
            subsamples=None,
            subsample_size=None,
            replace=false,
            settings=None,
            seed=None,
            n_jobs=1,
            progress=false,
        )
    )]
    fn fit(
        py: Python,
        y: Bound<'_, PyAny>,
        X: Bound<'_, PyAny>,
        y_observed: Option<Bound<'_, PyAny>>,
        sample_weight: Option<Bound<'_, PyAny>>,
        X_order: Option<Vec<(String, Vec<usize>)>>,
        y_order: Option<&str>,
        decreasing: bool,
        subsamples: Option<usize>,
        subsample_size: Option<Either<usize, f64>>,
        replace: bool,
        settings: Option<HashMap<String, Py<PyAny>>>,
        seed: Option<u64>,
        n_jobs: usize,
        progress: bool,
    ) -> PyResult<Self> {
        let (y, y_observed) = split_censored_outcome(&y, y_observed)?;
        // Before the indicator, so that errors about a structured y name y.
        let y = to_ndarray(&y)?;
        ensure_1d("y", &y)?;
        let y_observed = y_observed
            .as_ref()
            .map(extract_event_indicator)
            .transpose()?;
        let X = to_ndarray(&X)?;
        let sample_weight = sample_weight.as_ref().map(to_ndarray).transpose()?;
        if let Some(sample_weight) = &sample_weight {
            ensure_1d("sample_weight", sample_weight)?;
        }

        // Pick the storage precision from the user's input dtypes. Each (X, Y) combo lands
        // in its own FitImpl variant — no internal f64-widening. Weights carry a separate
        // dtype `W`; we detect it independently so f32 weights flow without a widen, and
        // default to f64 when no weight is provided (the impl will narrow once on read).
        let covariate_dtype = detect_input_dtype(&X);
        let threshold_dtype = detect_input_dtype(&y);
        let weight_dtype = sample_weight
            .as_ref()
            .map(detect_input_dtype)
            .unwrap_or(InputDtype::F64);

        let response_order = y_order
            .map(|name| {
                name.parse().map_err(|e| {
                    PyValueError::new_err(format!("response order name couldn't be parsed: {e}"))
                })
            })
            .transpose()?
            .unwrap_or(StochasticOrder::StochasticDominance);
        let settings =
            parse_config(settings, py).map_err(|e| PyValueError::new_err(e.to_string()))?;

        let progress_bar = progress.then(|| {
            ensure_notebook_mode_set(py);
            KdamProgress::new()
        });

        // Dispatch over the 2×2×2 = 8 (X, Y, W) precision combos. Each leaf calls
        // `fit_typed::<X, Y, W>` and wraps the result in the matching `FitImpl` variant.
        macro_rules! dispatch_fit {
            ($variant:ident, $x:ty, $y:ty, $w:ty) => {
                fit_typed::<$x, $y, $w>(
                    py,
                    y,
                    X,
                    y_observed,
                    sample_weight,
                    X_order,
                    response_order,
                    decreasing,
                    subsamples,
                    subsample_size,
                    replace,
                    settings,
                    seed,
                    n_jobs,
                    progress_bar.as_ref(),
                )
                .map(FitImpl::$variant)
            };
        }
        let inner = match (covariate_dtype, threshold_dtype, weight_dtype) {
            (InputDtype::F32, InputDtype::F32, InputDtype::F32) => {
                dispatch_fit!(F32F32, f32, f32, f32)
            }
            (InputDtype::F32, InputDtype::F32, InputDtype::F64) => {
                dispatch_fit!(F32F32, f32, f32, f64)
            }
            (InputDtype::F32, InputDtype::F64, InputDtype::F32) => {
                dispatch_fit!(F32F64, f32, f64, f32)
            }
            (InputDtype::F32, InputDtype::F64, InputDtype::F64) => {
                dispatch_fit!(F32F64, f32, f64, f64)
            }
            (InputDtype::F64, InputDtype::F32, InputDtype::F32) => {
                dispatch_fit!(F64F32, f64, f32, f32)
            }
            (InputDtype::F64, InputDtype::F32, InputDtype::F64) => {
                dispatch_fit!(F64F32, f64, f32, f64)
            }
            (InputDtype::F64, InputDtype::F64, InputDtype::F32) => {
                dispatch_fit!(F64F64, f64, f64, f32)
            }
            (InputDtype::F64, InputDtype::F64, InputDtype::F64) => {
                dispatch_fit!(F64F64, f64, f64, f64)
            }
        }?;

        if let Some(pb) = &progress_bar {
            pb.finish();
        }

        Ok(IDR { inner })
    }

    /// Predict the conditional mean.
    ///
    /// Parameters
    /// ----------
    /// X : array_like, shape (...,) or (..., d)
    ///     Covariate values at which to predict. The shape must be
    ///     compatible with the training covariates: (...,) or (..., 1) for
    ///     univariate models depending on how the covariates were supplied
    ///     initially, and (..., d) for multivariate models. Supports
    ///     broadcasting over leading dimensions.
    ///
    /// Returns
    /// -------
    /// numpy.ndarray
    ///     Predicted conditional means. The trailing covariate dimension is
    ///     consumed, so the output shape is the input shape without the last
    ///     axis (or unchanged for squeezed univariate input). The dtype
    ///     matches the model's response dtype (``thresholds.dtype``): f64
    ///     for models fitted with f64 responses, f32 for f32 responses. The
    ///     trapezoidal-sum integral is accumulated in f64 internally and
    ///     narrowed at the return, so f32 outputs stay accurate to f64
    ///     round-off for n_thresholds well above 10⁵.
    #[allow(clippy::type_complexity)]
    fn predict<'py>(
        &self,
        py: Python<'py>,
        X: AlignedArrayDyn<f64>,
    ) -> PyResult<Either<Bound<'py, PyArrayDyn<f64>>, Bound<'py, PyArrayDyn<f32>>>> {
        let cov = X.as_array();
        ensure_no_nan("X", &cov.view())?;
        match &self.inner {
            FitImpl::F32F64(_) | FitImpl::F64F64(_) => {
                let array = py.detach(|| match &self.inner {
                    FitImpl::F32F64(f) => predict_of(f, cov.view()),
                    FitImpl::F64F64(f) => predict_of(f, cov.view()),
                    _ => unreachable!(),
                });
                Ok(Either::Left(finalize(array, py)?))
            }
            FitImpl::F32F32(_) | FitImpl::F64F32(_) => {
                let array = py.detach(|| match &self.inner {
                    FitImpl::F32F32(f) => predict_of(f, cov.view()),
                    FitImpl::F64F32(f) => predict_of(f, cov.view()),
                    _ => unreachable!(),
                });
                Ok(Either::Right(finalize(array, py)?))
            }
        }
    }

    /// Predict the full CDF at all training thresholds.
    ///
    /// Parameters
    /// ----------
    /// X : array_like, shape (...,) or (..., d)
    ///     Covariate values at which to predict. The shape must be
    ///     compatible with the training covariates: (...,) or (..., 1) for
    ///     univariate models depending on how the covariates were supplied
    ///     initially, and (..., d) for multivariate models. Supports
    ///     broadcasting over leading dimensions.
    ///
    /// Returns
    /// -------
    /// numpy.ndarray
    ///     CDF values with shape ``(*input_shape_without_cov_dim, n_thresholds)``.
    ///     The last axis corresponds to the thresholds available via the
    ///     ``thresholds`` property.
    fn cdf<'py>(
        &self,
        py: Python<'py>,
        X: AlignedArrayDyn<f64>,
    ) -> PyResult<Bound<'py, PyArrayDyn<f32>>> {
        let cov = X.as_array();
        ensure_no_nan("X", &cov.view())?;
        let array = py.detach(|| dispatch_dtype!(&self.inner, fit => cdf_of(fit, cov.view())));
        finalize(array, py)
    }

    /// Evaluate the predicted CDF at specific response values.
    ///
    /// Unlike ``cdf``, which returns the CDF at all training thresholds,
    /// this method evaluates the CDF at arbitrary response values by
    /// interpolation.
    ///
    /// Parameters
    /// ----------
    /// X : array_like, shape (...,) or (..., d)
    ///     Covariate values at which to predict. The shape must be
    ///     compatible with the training covariates: (...,) or (..., 1) for
    ///     univariate models depending on how the covariates were supplied
    ///     initially, and (..., d) for multivariate models. Supports
    ///     broadcasting over leading dimensions. The last axis is consumed
    ///     as the covariate dimension (omitted for squeezed univariate
    ///     models).
    /// y : array_like
    ///     Response values at which to evaluate the CDF. Broadcast with the
    ///     covariate array (after the covariate dimension is consumed).
    ///
    /// Returns
    /// -------
    /// numpy.ndarray
    ///     CDF values ``P(Y <= y | X)`` with shape determined by
    ///     broadcasting the covariate and response arrays.
    fn cdf_at<'py>(
        &self,
        py: Python<'py>,
        X: AlignedArrayDyn<f64>,
        y: AlignedArrayDyn<f64>,
    ) -> PyResult<Bound<'py, PyArrayDyn<f32>>> {
        let cov = X.as_array();
        let thr = y.as_array();
        ensure_no_nan("X", &cov.view())?;
        ensure_no_nan("y", &thr.view())?;
        let result = py
            .detach(|| dispatch_dtype!(&self.inner, fit => cdf_at_of(fit, cov.view(), thr.view())));
        finalize(result, py)
    }

    /// Evaluate the predicted CDF on a grid of sorted covariates and sorted thresholds.
    ///
    /// This is a fast path for univariate (total-order) models that evaluates the CDF for
    /// every combination of covariate and threshold value. Both inputs must be sorted in
    /// non-decreasing order (this is validated).
    ///
    /// Parameters
    /// ----------
    /// X : array_like, shape (m,)
    ///     Covariate values (1-D), sorted in non-decreasing order.
    /// y : array_like, shape (k,)
    ///     Response (threshold) values (1-D), sorted in non-decreasing order.
    ///
    /// Returns
    /// -------
    /// numpy.ndarray, shape (m, k)
    ///     ``out[i, j]`` is ``P(Y <= y[j] | X = X[i])``.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the model was fitted on multivariate covariates, if an input
    ///     contains NaN, or if an input is not sorted.
    fn cdf_grid<'py>(
        &self,
        py: Python<'py>,
        X: AlignedArray1<f64>,
        y: AlignedArray1<f64>,
    ) -> PyResult<Bound<'py, PyArray2<f32>>> {
        let cov = X.as_array();
        let thr = y.as_array();
        ensure_no_nan("X", &cov.view())?;
        ensure_no_nan("y", &thr.view())?;
        ensure_sorted("X", &cov.view())?;
        ensure_sorted("y", &thr.view())?;
        // Multivariate models are rejected up front; for univariate models, detect fits
        // without any (uncensored) training data, whose CDF is 0 everywhere.
        let empty_total_fit = dispatch_dtype!(&self.inner, fit => match fit {
            Fit::Total { fit, .. } => Some(fit.thresholds.is_empty() || fit.covariates.is_empty()),
            Fit::Partial { .. } => None,
        });
        let Some(empty_fit) = empty_total_fit else {
            return Err(PyValueError::new_err(
                "cdf_grid is only supported for models fitted on univariate covariates",
            ));
        };
        // The core's grid scanner supports neither empty query grids nor empty fits;
        // both have well-defined all-zero results.
        if cov.is_empty() || empty_fit {
            let result = Array2::zeros([cov.len(), thr.len()]);
            return Ok(result.into_pyarray(py));
        }
        let flat: Vec<f32> = match &self.inner {
            FitImpl::F32F32(Fit::Total { fit, .. }) => fit
                .predict_grid(cov.iter().map(|&v| v as f32), thr.iter().map(|&v| v as f32))
                .collect(),
            FitImpl::F32F64(Fit::Total { fit, .. }) => fit
                .predict_grid(cov.iter().map(|&v| v as f32), thr.iter().copied())
                .collect(),
            FitImpl::F64F32(Fit::Total { fit, .. }) => fit
                .predict_grid(cov.iter().copied(), thr.iter().map(|&v| v as f32))
                .collect(),
            FitImpl::F64F64(Fit::Total { fit, .. }) => fit
                .predict_grid(cov.iter().copied(), thr.iter().copied())
                .collect(),
            _ => unreachable!("partial-order fits are rejected above"),
        };
        let result = Array2::from_shape_vec([cov.len(), thr.len()], flat).unwrap();
        Ok(result.into_pyarray(py))
    }

    /// Compute quantiles of the predicted distribution.
    ///
    /// Parameters
    /// ----------
    /// X : array_like, shape (...,) or (..., d)
    ///     Covariate values at which to predict. The shape must be
    ///     compatible with the training covariates: (...,) or (..., 1) for
    ///     univariate models depending on how the covariates were supplied
    ///     initially, and (..., d) for multivariate models. Supports
    ///     broadcasting over leading dimensions. The last axis is consumed
    ///     as the covariate dimension (omitted for squeezed univariate
    ///     models).
    /// q : array_like
    ///     Quantile levels in [0, 1]. Broadcast with the covariate array
    ///     (after the covariate dimension is consumed).
    /// upper : bool, optional
    ///     If False (default), return the lower quantile (left-continuous
    ///     inverse). If True, return the upper quantile (right-continuous
    ///     inverse).
    ///
    /// Returns
    /// -------
    /// numpy.ndarray
    ///     Quantile values with shape determined by broadcasting the
    ///     covariate and quantile-level arrays.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If any quantile level in ``q`` is outside ``[0, 1]`` or NaN.
    #[pyo3(
        signature = (
            X,
            q,
            upper=false,
        )
    )]
    fn quantile<'py>(
        &self,
        py: Python<'py>,
        X: AlignedArrayDyn<f64>,
        q: AlignedArrayDyn<f64>,
        upper: bool,
    ) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
        let cov = X.as_array();
        let prb = q.as_array();
        ensure_no_nan("X", &cov.view())?;
        // The core `quantile` asserts this range; raise a proper ValueError instead of
        // surfacing a Rust panic.
        if let Some(&bad) = prb.iter().find(|p| !(0.0..=1.0).contains(*p)) {
            return Err(PyValueError::new_err(format!(
                "quantile levels q must be in [0, 1], got {bad}"
            )));
        }
        let output = py.detach(
            || dispatch_dtype!(&self.inner, fit => quantile_of(fit, cov.view(), prb.view(), upper)),
        );
        finalize(output, py)
    }

    /// The unique training covariates (read-only).
    ///
    /// For univariate (squeezed) models this is a 1-D array. For
    /// univariate models fitted with a 2-D input ``(n, 1)`` this is a
    /// 2-D array with one column. For multivariate models this is a 2-D
    /// array of shape ``(n_unique, d)``.
    #[getter]
    fn X<'py>(this: Bound<'py, Self>) -> PyResult<Bound<'py, PyUntypedArray>> {
        dispatch_dtype!(&this.get().inner, fit => x_view(fit, &this))
    }

    /// The unique training response thresholds (read-only).
    ///
    /// A sorted 1-D array of the distinct training responses, without the
    /// censored ones and those of zero weight. These are the points at which
    /// ``cdf`` returns values.
    #[getter]
    fn thresholds<'py>(this: Bound<'py, Self>) -> PyResult<Bound<'py, PyUntypedArray>> {
        dispatch_dtype!(&this.get().inner, fit => thresholds_view(fit, &this))
    }

    fn __repr__(&self) -> String {
        let (order, n_covariates, covariate_dim, n_thresholds, n_subsamples, increasing) =
            self.summary();
        let (x_dtype, y_dtype) = self.dtype_names();
        let direction = if increasing {
            "increasing"
        } else {
            "decreasing"
        };
        let mut parts = vec![
            format!("covariates={n_covariates}"),
            format!("dim={covariate_dim}"),
            format!("thresholds={n_thresholds}"),
            format!("order='{order}'"),
            format!("direction='{direction}'"),
            format!("X={x_dtype}"),
            format!("y={y_dtype}"),
        ];
        if n_subsamples > 1 {
            parts.push(format!("subsamples={n_subsamples}"));
        }
        format!("IDR({})", parts.join(", "))
    }

    fn __str__(&self) -> String {
        let (order, n_covariates, covariate_dim, n_thresholds, n_subsamples, increasing) =
            self.summary();
        let (x_dtype, y_dtype) = self.dtype_names();
        let direction = if increasing {
            "increasing"
        } else {
            "decreasing"
        };
        let mut lines = vec![
            "Isotonic Distributional Regression model".to_string(),
            format!("  Order:       {order} ({direction})"),
            format!(
                "  Covariates:  {n_covariates} unique value{} ({covariate_dim}-dimensional, {x_dtype})",
                if n_covariates == 1 { "" } else { "s" }
            ),
            format!(
                "  Thresholds:  {n_thresholds} unique value{} ({y_dtype})",
                if n_thresholds == 1 { "" } else { "s" }
            ),
        ];
        if n_subsamples > 1 {
            lines.push(format!("  Subsamples:  {n_subsamples}"));
        }
        lines.join("\n")
    }

    // Pickle: return (callable, args). The variant of `FitImpl` is the dtype combo, so
    // postcard round-trips it directly via serde's variant tag.
    fn __reduce_ex__<'py>(&self, py: Python<'py>, _protocol: u8) -> PyResult<Bound<'py, PyTuple>> {
        let buf =
            postcard::to_allocvec(&self.inner).map_err(|e| PyException::new_err(e.to_string()))?;
        let bytes = PyBytes::new(py, &buf);
        let ctor = py.get_type::<Self>().getattr("_from_bytes")?;
        let args = PyTuple::new(py, [bytes])?;
        // Return the 2‑tuple (callable, args) as a Python tuple
        PyTuple::new(py, [ctor, args.into_any()])
    }

    #[classmethod]
    fn _from_bytes(_cls: &Bound<'_, PyType>, b: &[u8]) -> PyResult<Self> {
        let inner: FitImpl =
            postcard::from_bytes(b).map_err(|e| PyException::new_err(e.to_string()))?;
        Ok(IDR { inner })
    }

    /// Create an IDR model from pre-computed CDFs, covariates, and thresholds.
    ///
    /// Parameters
    /// ----------
    /// cdfs : array_like, shape (n_covariates, n_thresholds)
    ///     Matrix of CDF values (one row per unique covariate). Interpreted
    ///     as ``np.float32`` internally, which matches the algorithm's
    ///     storage precision: CDFs are always kept in f32 inside an IDR fit
    ///     regardless of the covariate/threshold dtype. ``np.float64`` input
    ///     is accepted but silently narrowed to ``np.float32`` with no
    ///     warning. The narrowed values are bit-identical to what a fresh
    ///     ``IDR(...)`` fit would produce (storage is f32 either way), but
    ///     precision is lost relative to the user's f64 input — pre-round
    ///     to f32 on the caller side if you want to make the narrowing
    ///     explicit. Pass ``np.float32`` to avoid the silent cast.
    /// X : array_like, shape (n_covariates,) or (n_covariates, d)
    ///     Unique covariate values in strictly increasing lexicographic
    ///     order. The covariate storage dtype follows the array's dtype
    ///     (``np.float32`` or ``np.float64``).
    /// y : array_like, shape (n_thresholds,)
    ///     Unique thresholds in strictly increasing order. The threshold
    ///     storage dtype follows the array's dtype (``np.float32`` or
    ///     ``np.float64``).
    /// global_cdf : array_like, shape (n_thresholds,), optional
    ///     For multivariate covariates, the CDF prediction for covariates
    ///     that are incomparable to every training covariate. When omitted,
    ///     approximated by the unweighted average of the per-covariate CDFs.
    ///     Same dtype convention as ``cdfs``: interpreted as ``np.float32``,
    ///     and ``np.float64`` input is silently narrowed.
    /// decreasing : bool, optional
    ///     Whether the CDFs belong to a decreasing model, as for ``IDR``.
    ///     Default is False. Predictions between multivariate covariates
    ///     depend on it, and the CDFs are not checked against it.
    /// X_order : list of (str, list of int), optional
    ///     The partial order on the covariate space that the CDFs belong to,
    ///     as for ``IDR``. By default, multivariate covariates are compared
    ///     componentwise and univariate covariates have a total order.
    ///
    /// Returns
    /// -------
    /// IDR
    ///     A fitted IDR model.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If dimensions are inconsistent, thresholds or covariates are not
    ///     finite, thresholds are not strictly increasing, covariates are not
    ///     in strictly increasing lexicographic order, or covariates that are
    ///     equivalent under ``X_order`` have different CDFs.
    #[classmethod]
    #[pyo3(signature = (cdfs, X, y, global_cdf=None, decreasing=false, X_order=None))]
    fn from_cdfs(
        _cls: &Bound<'_, PyType>,
        cdfs: AlignedArray2<f32>,
        X: Bound<'_, PyAny>,
        y: Bound<'_, PyAny>,
        global_cdf: Option<AlignedArray1<f32>>,
        decreasing: bool,
        X_order: Option<Vec<(String, Vec<usize>)>>,
    ) -> PyResult<Self> {
        let X = to_ndarray(&X)?;
        let y = to_ndarray(&y)?;
        ensure_1d("y", &y)?;
        // Pick the storage precision from the user's input dtypes (same convention as `fit`).
        let covariate_dtype = detect_input_dtype(&X);
        let threshold_dtype = detect_input_dtype(&y);
        let inner = match (covariate_dtype, threshold_dtype) {
            (InputDtype::F32, InputDtype::F32) => {
                from_cdfs_typed::<f32, f32>(cdfs, X, y, global_cdf, decreasing, X_order)
                    .map(FitImpl::F32F32)
            }
            (InputDtype::F32, InputDtype::F64) => {
                from_cdfs_typed::<f32, f64>(cdfs, X, y, global_cdf, decreasing, X_order)
                    .map(FitImpl::F32F64)
            }
            (InputDtype::F64, InputDtype::F32) => {
                from_cdfs_typed::<f64, f32>(cdfs, X, y, global_cdf, decreasing, X_order)
                    .map(FitImpl::F64F32)
            }
            (InputDtype::F64, InputDtype::F64) => {
                from_cdfs_typed::<f64, f64>(cdfs, X, y, global_cdf, decreasing, X_order)
                    .map(FitImpl::F64F64)
            }
        }?;
        Ok(IDR { inner })
    }
}

/// Body of `summary` — generic over the inner `Fit<X, Y>`.
fn summary_of<X: Float, Y: Float>(
    fit: &Fit<X, Y>,
) -> (&'static str, usize, usize, usize, usize, bool) {
    match fit {
        Fit::Total { fit, .. } => (
            "total",
            fit.covariates.len(),
            1,
            fit.thresholds.len(),
            fit.fits.len(),
            fit.fits.first().is_none_or(|f| f.increasing),
        ),
        Fit::Partial { fit, .. } => {
            let dim = fit.covariate_groups.dimension;
            (
                "partial",
                fit.covariates.len() / dim,
                dim,
                fit.thresholds.len(),
                fit.fits.len(),
                fit.fits.first().is_none_or(|f| f.increasing),
            )
        }
    }
}

impl IDR {
    /// Returns (order, n_covariates, covariate_dim, n_thresholds, n_subsamples, increasing).
    fn summary(&self) -> (&'static str, usize, usize, usize, usize, bool) {
        dispatch_dtype!(&self.inner, fit => summary_of(fit))
    }

    /// NumPy-style dtype names for `.X` and `.thresholds`, derived from the FitImpl variant.
    fn dtype_names(&self) -> (&'static str, &'static str) {
        match &self.inner {
            FitImpl::F32F32(_) => ("float32", "float32"),
            FitImpl::F32F64(_) => ("float32", "float64"),
            FitImpl::F64F32(_) => ("float64", "float32"),
            FitImpl::F64F64(_) => ("float64", "float64"),
        }
    }
}

/// kdam-backed progress tracker.
///
/// `Mutex<Bar>` provides `Send + Sync`. kdam internally rate-limits redraws so calls to
/// `update(1)` are dominated by an integer increment; lock contention is negligible compared
/// to the per-threshold work that wraps each call.
struct KdamProgress {
    bar: Mutex<Bar>,
}

impl KdamProgress {
    fn new() -> Self {
        Self {
            // The widget in a notebook keeps the total that the bar is created with.
            bar: Mutex::new(tqdm!(
                total = subagging::TRACKER_STEPS,
                force_refresh = true,
                desc = "Fitting IDR"
            )),
        }
    }
}

impl ProgressTracker for KdamProgress {
    fn set_total(&self, n: usize) {
        if let Ok(mut bar) = self.bar.lock() {
            bar.total = n;
        }
    }
    /// Should not be called too frequently.
    fn increment(&self) {
        if let Ok(mut bar) = self.bar.lock() {
            let _ = bar.update(1);
        }
    }

    fn finish(&self) {
        if let Ok(mut bar) = self.bar.lock() {
            let _ = bar.refresh();
        }
    }
}

/// Switch kdam into widget rendering mode inside a Jupyter / IPython kernel. Without this,
/// kdam falls back to `\r`-based stderr output which renders as a wall of duplicate lines in
/// notebooks.
///
/// Only if the modules that kdam makes the widget with can be imported: it panics otherwise,
/// and a kernel does not need `ipywidgets` to run.
///
/// Deliberately not cached in a `OnceLock`: threads waiting on one while another runs the
/// check (Python code) deadlock, holding the GIL or blocking a free-threaded stop-the-world
/// pause. The check is a dict lookup, plus two imports in a kernel, and `set_notebook` an
/// idempotent atomic store.
fn ensure_notebook_mode_set(py: Python) {
    let in_jupyter = py
        .import("sys")
        .and_then(|sys| sys.getattr("modules"))
        .and_then(|m| m.contains("ipykernel"))
        .unwrap_or(false);
    if in_jupyter && py.import("ipywidgets").is_ok() && py.import("IPython.display").is_ok() {
        kdam::set_notebook(true);
    }
}

fn finalize<T: numpy::Element>(
    result: Result<Array<T, IxDyn>, Error>,
    py: Python,
) -> PyResult<Bound<PyArrayDyn<T>>> {
    let array = result.map_err(|e| PyValueError::new_err(e.to_string()))?;
    // `cdf` adds an axis to those of its input.
    ensure_supported_ndim("the result", array.ndim())?;
    Ok(array.into_pyarray(py))
}

fn broadcast(covariate: &[usize], other: &[usize]) -> Result<Vec<usize>, Error> {
    broadcast_shapes([covariate, other]).ok_or_else(|| Error::ShapeMismatch {
        covariate_shape: covariate.to_vec(),
        other_shape: other.to_vec(),
    })
}

fn parse_covariates<'a, F: Float + Element>(
    covariates: &'a PyReadonlyArrayDyn<'_, F>,
) -> PyResult<Covariates<'a, F>> {
    match covariates.shape() {
        &[0] => Err(PyValueError::new_err(
            "covariates: Expected a non-empty array",
        )),
        &[n] => Ok(Covariates {
            slice: row_major(covariates.as_array()),
            n,
            dimension: 1,
            squeeze: true,
        }),
        &[_, 0] => Err(PyValueError::new_err(
            "covariates: Last dimension has size 0, expected a non-empty array instead",
        )),
        &[0, _] => Err(PyValueError::new_err(
            "covariates: Expected a non-empty array",
        )),
        &[n, dimension] => Ok(Covariates {
            slice: row_major(covariates.as_array()),
            n,
            dimension,
            squeeze: false,
        }),
        shape => Err(PyValueError::new_err(format!(
            "covariates: Expected a 1D or 2D array, got {}D array instead",
            shape.len(),
        ))),
    }
}

fn parse_covariate_order(
    x_order: Option<Vec<(String, Vec<usize>)>>,
    dimension: usize,
) -> PyResult<Option<CovariateGroups>> {
    x_order
        .map(|orders| {
            CovariateGroups::parse(orders, dimension).map_err(|e| {
                PyValueError::new_err(format!("covariate groups couldn't be parsed: {e}"))
            })
        })
        .transpose()
}

/// Represents a 2d array.
///
/// TODO: Replace with something from an existing library?
struct Covariates<'a, F: Clone> {
    slice: Cow<'a, [F]>,
    n: usize,
    dimension: usize,
    squeeze: bool,
}

fn parse_config(
    maybe_config: Option<HashMap<String, Py<PyAny>>>,
    py: Python,
) -> Result<EitherOrBoth<partial_order::Config, total_order::Config>, Error> {
    let mut partial_order_config = partial_order::Config::default();
    let total_order_config = total_order::Config;

    let Some(mut config) = maybe_config else {
        return Ok(Both(partial_order_config, total_order_config));
    };

    // Track whether any of the configs is modified
    let mut any_partial_order_options = false;
    let any_total_order_options = false;

    // No fields are shared between them

    // Partial order config fields
    if let Some(map) = config.remove("solver_settings") {
        any_partial_order_options = true;
        let mut settings = mem::take(&mut partial_order_config.solver_settings);
        let settings_map = map.extract::<HashMap<String, Py<PyAny>>>(py).map_err(|_| {
            Error::ConfigParseError("solver_settings should be a dictionary with string keys")
        })?;

        for (key, value) in &settings_map {
            match key.as_str() {
                "verbose" => {
                    let v = value
                        .extract::<bool>(py)
                        .map_err(|_| Error::ConfigParseError("verbose should be a boolean"))?;
                    settings = settings.verbose(v);
                }
                "eps_abs" => {
                    let v = value
                        .extract::<f64>(py)
                        .ok()
                        .filter(|v| v.is_finite() && *v >= 0.0)
                        .ok_or(Error::ConfigParseError(
                            "eps_abs should be a finite non-negative float",
                        ))?;
                    settings = settings.eps_abs(v);
                }
                "eps_rel" => {
                    let v = value
                        .extract::<f64>(py)
                        .ok()
                        .filter(|v| v.is_finite() && *v >= 0.0)
                        .ok_or(Error::ConfigParseError(
                            "eps_rel should be a finite non-negative float",
                        ))?;
                    settings = settings.eps_rel(v);
                }
                "max_iter" => {
                    let v = value.extract::<u32>(py).ok().filter(|v| *v >= 1).ok_or(
                        Error::ConfigParseError("max_iter should be a positive integer"),
                    )?;
                    settings = settings.max_iter(v);
                }
                _ => {
                    return Err(Error::ConfigParseError(
                        "unknown solver_settings key, they need to be added individually in the isodistrreg rust package",
                    ));
                }
            }
        }

        partial_order_config.solver_settings = settings;
    }

    // Reject any leftover top-level keys. Anything still in `config` here is unrecognized.
    // `epsilon` and `osqp_settings` are called out by name because older versions accepted
    // them; silently ignoring either on upgrade would be a backwards-compatibility trap.
    if let Some(key) = config.keys().next() {
        if key == "epsilon" {
            return Err(Error::ConfigParseError(
                "unknown settings key: 'epsilon' was removed (total-order Config no longer has tunable parameters); known keys: 'solver_settings'",
            ));
        }
        if key == "osqp_settings" {
            return Err(Error::ConfigParseError(
                "unknown settings key: 'osqp_settings' was renamed to 'solver_settings' (the key names inside it are unchanged)",
            ));
        }
        return Err(Error::ConfigParseError(
            "unknown settings key, known keys: 'solver_settings'",
        ));
    }

    // Total-order Config has no tunable knobs at present, so `any_total_order_options` is always
    // false. Keep the dispatch shape in case future total-order options are added.
    match (any_partial_order_options, any_total_order_options) {
        (false, false) => Ok(Both(partial_order_config, total_order_config)),
        (true, false) => Ok(Left(partial_order_config)),
        (false, true) => Ok(Right(total_order_config)),
        (true, true) => Err(Error::ConfigParseError(
            "mixing partial and total order settings",
        )),
    }
}

/// Compute an isotonic regression for the mean.
///
/// Fits values that minimize a weighted squared error subject to a monotonicity
/// constraint over the **last** broadcast axis. Outer broadcast axes describe
/// independent regressions, and the broadcast shape determines the output shape.
///
/// One of four schemes is chosen automatically:
///
/// 1. **Indexed total order** — `covariates` and `constraints` both ``None``.
///    Each cell along the last broadcast axis is ordered by its index.
/// 2. **1-D covariate** — `covariates` broadcasts together with `responses`
///    and `weights`. Each cell is one observation. Equal covariate values are
///    pooled, so the output's last axis can be shorter than the input's.
/// 3. **Multidimensional covariate** — `covariates` has a trailing axis of
///    length ``d > 1`` that does not broadcast with `responses` (or `weights`).
///    Each ``d``-row is one observation, compared componentwise.
/// 4. **Custom partial order** — `constraints` is an ``(m, 2)`` array of index
///    pairs ``(i, j)`` meaning "observation ``i`` precedes ``j``". The same
///    edge set is applied to every regression along the last broadcast axis.
///
/// `covariates` and `constraints` are mutually exclusive. In cases 2 and 3,
/// outputs are returned in the order of the (sorted, lexicographic for case 3)
/// unique covariate values.
///
/// Parameters
/// ----------
/// y : array_like
///     Finite response values; the last broadcast axis is the regression axis.
/// X : array_like, optional
///     Order-defining covariates. A trailing axis of length ``d > 1`` triggers
///     the multidimensional case.
/// sample_weight : array_like, optional
///     Non-negative observation weights, at least one of them positive in each
///     regression. Defaults to uniform weights. An observation of weight zero
///     has no influence on the other fitted values; its own is one that
///     satisfies the order.
/// decreasing : bool, default False
///     Fit a monotone-decreasing regression instead of increasing.
/// constraints : array_like of shape (m, 2), optional
///     Partial-order edges as ``(i, j)`` pairs of non-negative integer indices.
///
/// Returns
/// -------
/// numpy.ndarray of float64
///     Fitted values, broadcast across outer axes.
///
/// Raises
/// ------
/// ValueError
///     If shapes cannot be broadcast, if both `covariates` and `constraints`
///     are given, if `y` is not finite, if all weights of a regression are
///     zero, if `constraints` contains invalid indices or a cycle, if a
///     regression with `constraints` or a multidimensional covariate has more
///     than 8192 distinct points, or if independent regressions over the outer
///     broadcast axes produce outputs of different lengths (see last example).
///
/// Examples
/// --------
/// **Case 1** — indexed total order. Pools the non-monotone sequence to its
/// running mean:
///
///     >>> isotonic_regression([4.0, 3.0, 2.0])
///     array([3., 3., 3.])
///
/// **Case 2** — 1-D covariate. Observations are paired with covariate values;
/// equal covariates pool, and the output is in sorted-covariate order:
///
///     >>> isotonic_regression([4.0, 3.0, 2.0], X=[2.0, 1.0, 1.0])
///     array([2.5, 4. ])
///
/// **Case 3** — multidimensional covariate. Each row of `X` is a
/// ``d``-dim point, compared componentwise; outputs follow lexicographic order
/// of unique rows:
///
///     >>> X = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
///     >>> isotonic_regression([1.0, 2.0, 3.0, 4.0], X=X)
///     array([1., 3., 2., 4.])
///
/// **Case 4** — explicit partial order. Here, the single edge ``1 -> 0`` forces
/// the second observation to precede the first, pooling them:
///
///     >>> isotonic_regression([1.0, 2.0], constraints=[(1, 0)])
///     array([1.5, 1.5])
///
/// **Broadcasting** — run a stack of regressions in parallel. With responses
/// of shape ``(2, 3)``, two independent length-3 regressions run:
///
///     >>> import numpy as np
///     >>> isotonic_regression(np.array([[4.0, 3.0, 2.0], [1.0, 2.0, 3.0]]))
///     array([[3., 3., 3.],
///            [1., 2., 3.]])
///
/// Outer axes can come from any input; the result takes the broadcast shape:
///
///     >>> isotonic_regression(
///     ...     np.arange(12).reshape(3, 4),
///     ...     sample_weight=np.arange(1, 13).reshape(1, 1, 3, 4),
///     ... ).shape
///     (1, 1, 3, 4)
///
/// **Output-length mismatch** — covariate pooling is per-regression, so a
/// regression whose covariates contain duplicates produces a shorter output
/// than one with all unique values. When the resulting outputs would not
/// stack into a rectangular array, the call is rejected:
///
///     >>> responses = np.arange(12).reshape(3, 4)
///     >>> X = np.stack([np.arange(4), np.ones(4), np.arange(4)])
///     >>> isotonic_regression(responses, X=X)
///     Traceback (most recent call last):
///         ...
///     ValueError: not all regression results have the same length
#[allow(non_snake_case)]
#[pyfunction(
    signature = (
        y,
        X=None,
        sample_weight=None,
        decreasing=false,
        constraints=None,
    )
)]
fn isotonic_regression<'py>(
    py: Python<'py>,
    y: AlignedArrayDyn<'py, f64>,
    X: Option<AlignedArrayDyn<'py, f64>>,
    sample_weight: Option<AlignedArrayDyn<'py, f64>>,
    decreasing: bool,
    constraints: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
    if X.is_some() && constraints.is_some() {
        return Err(PyValueError::new_err(
            "supply either totally ordered covariates or partial order constraints, not both",
        ));
    }

    let mut responses = y.as_array();
    if responses.ndim() == 0 {
        // The regression runs over the last axis, so there has to be one.
        responses.insert_axis_inplace(Axis(0));
    }
    // The core kernels assume comparable responses and non-negative weights: NaN, which is
    // also the mean of opposite infinities, panics in the pooling comparators, and a
    // negative weight inside a positive-sum pool is silently folded into the weighted mean.
    ensure_no_nan("y", &responses.view())?;
    if responses.iter().any(|v| v.is_infinite()) {
        return Err(PyValueError::new_err("y must contain only finite values"));
    }
    if let Some(w) = sample_weight.as_ref() {
        let w_arr = w.as_array();
        if w_arr.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err(PyValueError::new_err(
                "sample_weight must contain only finite non-negative values",
            ));
        }
        // Broadcasting repeats these lanes, so they stand for those of every regression.
        if w_arr
            .rows()
            .into_iter()
            .any(|lane| !lane.is_empty() && lane.iter().all(|&v| v == 0.0))
        {
            return Err(PyValueError::new_err(
                "sample_weight must contain at least one positive value for each regression",
            ));
        }
    }
    let unit_weight = ArrayD::ones(IxDyn(&[1]));
    let weights = sample_weight
        .as_ref()
        .map(|w| w.as_array())
        .unwrap_or_else(|| unit_weight.view());

    if let Some(covariates_like) = X.as_ref() {
        let covariates = covariates_like.as_array();
        ensure_no_nan("X", &covariates.view())?;
        // First try to broadcast all three arrays together (covariate treated as 1-D).
        // On failure, treat the covariate's last axis as the covariate dimension.
        if let Some(shape) =
            broadcast_shapes([covariates.shape(), responses.shape(), weights.shape()])
        {
            isotonic_1d_covariate(py, covariates, responses, weights, shape, decreasing)
        } else {
            isotonic_multidim_covariate(py, covariates, responses, weights, decreasing)
        }
    } else if let Some(constraints) = constraints.as_ref() {
        let constraints = extract_constraints(constraints)?;
        isotonic_constrained(py, responses, weights, constraints.as_array(), decreasing)
    } else {
        isotonic_indexed(py, responses, weights, decreasing)
    }
}

/// Extract constraint edges, accepting only whole numbers.
///
/// They stay floats, which represent every index that can be in bounds exactly: a cast to
/// `usize` would truncate a fractional index and wrap a negative one around to another
/// number, without a word.
fn extract_constraints<'py>(constraints: &Bound<'py, PyAny>) -> PyResult<AlignedArray2<'py, f64>> {
    let array = to_ndarray(constraints)?;
    if array.ndim() != 2 || array.shape()[1] != 2 {
        return Err(PyValueError::new_err(
            "constraints must be of dimension (m, 2)",
        ));
    }
    if !array.is_empty() && !matches!(array.dtype().kind(), b'i' | b'u' | b'f' | b'O') {
        return Err(PyValueError::new_err(format!(
            "constraints must contain integer indices, got an array of dtype {}",
            array.dtype().str()?
        )));
    }
    let edges: AlignedArray2<f64> = array.extract()?;
    if let Some(index) = edges.as_array().iter().find(|v| v.fract() != 0.0) {
        return Err(PyValueError::new_err(format!(
            "constraints must contain integer indices, got {index}"
        )));
    }
    Ok(edges)
}

fn broadcast_err(names: &str, shapes: &[&[usize]]) -> PyErr {
    PyValueError::new_err(format!(
        "{names} could not be broadcast together with shapes {shapes:?}"
    ))
}

/// No covariate, no constraint: each cell along the last broadcast axis is indexed in order.
/// Output shape equals the broadcast shape, so we preallocate and fill in place.
fn isotonic_indexed<'py>(
    py: Python<'py>,
    y: ArrayViewD<'_, f64>,
    sampel_weight: ArrayViewD<'_, f64>,
    decreasing: bool,
) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
    fn run<D: Direction>(
        output: &mut ArrayD<f64>,
        responses: ArrayViewD<'_, f64>,
        weights: ArrayViewD<'_, f64>,
        axis: Axis,
    ) {
        Zip::from(output.lanes_mut(axis))
            .and(responses.lanes(axis))
            .and(weights.lanes(axis))
            .for_each(|o, r, w| {
                write_lane(
                    o,
                    total_order::tonic_regression_pre_sorted::<D, f64, _>(
                        r.iter().copied().zip(w.iter().copied()),
                    ),
                );
            });
    }

    let shape = broadcast_shapes([y.shape(), sampel_weight.shape()]).ok_or_else(|| {
        broadcast_err("responses and weights", &[y.shape(), sampel_weight.shape()])
    })?;
    let axis = Axis(shape.len() - 1);
    let mut output = ArrayD::zeros(IxDyn(&shape));
    let responses = y.broadcast(IxDyn(&shape)).unwrap();
    let weights = sampel_weight.broadcast(IxDyn(&shape)).unwrap();

    match decreasing {
        false => run::<Increasing>(&mut output, responses, weights, axis),
        true => run::<Decreasing>(&mut output, responses, weights, axis),
    }
    Ok(output.into_pyarray(py))
}

/// User-supplied partial-order edges on the last broadcast axis. Responses and weights broadcast;
/// the same edge set is applied to each lane. Output shape equals the broadcast shape.
fn isotonic_constrained<'py>(
    py: Python<'py>,
    y: ArrayViewD<'_, f64>,
    weight: ArrayViewD<'_, f64>,
    constraint: ArrayView2<'_, f64>,
    decreasing: bool,
) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
    fn run<D: Direction>(
        output: &mut ArrayD<f64>,
        responses: ArrayViewD<'_, f64>,
        weights: ArrayViewD<'_, f64>,
        edges: &[(usize, usize)],
        axis: Axis,
    ) {
        Zip::from(output.lanes_mut(axis))
            .and(responses.lanes(axis))
            .and(weights.lanes(axis))
            .for_each(|o, r, w| {
                let obs = r.iter().zip(w.iter()).map(|(&r, &w)| Observation {
                    x: (),
                    y: r,
                    observed: (),
                    weight: w,
                });
                write_lane(
                    o,
                    partial_order::tonic_regression_pre_sorted::<D, _, _>(
                        obs,
                        edges,
                        &Average::new(),
                    ),
                );
            });
    }

    let shape = broadcast_shapes([y.shape(), weight.shape()])
        .ok_or_else(|| broadcast_err("responses and weights", &[y.shape(), weight.shape()]))?;
    let axis = Axis(shape.len().max(1) - 1);
    let mut output = ArrayD::zeros(IxDyn(&shape));
    let responses = y.broadcast(IxDyn(&shape)).unwrap();
    let weights = weight.broadcast(IxDyn(&shape)).unwrap();

    // The core asserts edge validity (index bounds, DAG); raise ValueErrors here instead
    // of surfacing Rust panics.
    let n = shape.last().copied().unwrap_or(1);
    check_partial_order_size(n)?;
    let mut edges = Vec::with_capacity(constraint.nrows());
    for row in constraint.outer_iter() {
        let (i, j) = (row[0], row[1]);
        let in_bounds = 0.0..n as f64;
        if !in_bounds.contains(&i) || !in_bounds.contains(&j) {
            return Err(PyValueError::new_err(format!(
                "constraint edge ({i}, {j}) is out of bounds for {n} observations"
            )));
        }
        edges.push((i as usize, j as usize));
        if i == j {
            return Err(PyValueError::new_err(format!(
                "constraint edge ({i}, {j}) is a self-loop; constraints must form an acyclic partial order"
            )));
        }
    }
    // Kahn's algorithm to detect cycles.
    let mut indegree = vec![0usize; n];
    let mut adjacency = vec![Vec::new(); n];
    for &(i, j) in &edges {
        adjacency[i].push(j);
        indegree[j] += 1;
    }
    let mut queue: Vec<usize> = (0..n).filter(|&v| indegree[v] == 0).collect();
    let mut visited = 0;
    while let Some(v) = queue.pop() {
        visited += 1;
        for &w in &adjacency[v] {
            indegree[w] -= 1;
            if indegree[w] == 0 {
                queue.push(w);
            }
        }
    }
    if visited != n {
        return Err(PyValueError::new_err(
            "constraints contain a cycle; they must form an acyclic partial order",
        ));
    }

    match decreasing {
        false => run::<Increasing>(&mut output, responses, weights, &edges, axis),
        true => run::<Decreasing>(&mut output, responses, weights, &edges, axis),
    }
    Ok(output.into_pyarray(py))
}

/// Covariate broadcasts alongside responses and weights: each cell along the last broadcast
/// axis is one `(covariate, response, weight)` observation, and that axis is regressed over.
/// Duplicate covariate values collapse, so the output axis can be shorter than the input.
fn isotonic_1d_covariate<'py>(
    py: Python<'py>,
    x: ArrayViewD<'_, f64>,
    y: ArrayViewD<'_, f64>,
    weight: ArrayViewD<'_, f64>,
    shape: Vec<usize>,
    decreasing: bool,
) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
    fn run<D: Direction>(
        x: ArrayViewD<'_, f64>,
        y: ArrayViewD<'_, f64>,
        weight: ArrayViewD<'_, f64>,
        axis: Axis,
    ) -> PyResult<(Vec<f64>, usize)> {
        let mut flat = Vec::new();
        let mut output_length: Option<usize> = None;
        // Not `Zip`: it may visit the lanes in any order, and `flat` is row-major.
        for (c, r, w) in izip!(x.lanes(axis), y.lanes(axis), weight.lanes(axis)) {
            let iter = total_order::tonic_regression::<D, f64, _>(izip!(
                c.iter().copied(),
                r.iter().copied(),
                w.iter().copied(),
            ));
            reconcile_length(&mut output_length, iter.len())?;
            flat.extend(iter);
        }
        Ok((flat, output_length.unwrap_or(0)))
    }

    let axis = Axis(shape.len() - 1);
    let covariates = x.broadcast(IxDyn(&shape)).unwrap();
    let responses = y.broadcast(IxDyn(&shape)).unwrap();
    let weights = weight.broadcast(IxDyn(&shape)).unwrap();

    let (flat, output_length) = match decreasing {
        false => run::<Increasing>(covariates, responses, weights, axis)?,
        true => run::<Decreasing>(covariates, responses, weights, axis)?,
    };

    let mut result_shape = shape;
    *result_shape.last_mut().unwrap() = output_length;
    Ok(ArrayD::from_shape_vec(IxDyn(&result_shape), flat)
        .unwrap()
        .into_pyarray(py))
}

/// Covariate has a trailing axis of length `d > 1`: each `(..., d)` row is one multidimensional
/// covariate, compared componentwise. Responses and weights broadcast with everything except
/// that last axis. The output axis is the number of unique covariate rows per regression.
fn isotonic_multidim_covariate<'py>(
    py: Python<'py>,
    x: ArrayViewD<'_, f64>,
    y: ArrayViewD<'_, f64>,
    weight: ArrayViewD<'_, f64>,
    decreasing: bool,
) -> PyResult<Bound<'py, PyArrayDyn<f64>>> {
    let c_shape = x.shape();
    let covariate_dimension = *c_shape.last().unwrap_or(&1);
    let broadcast_err = || {
        broadcast_err(
            "covariates, responses, and weights",
            &[c_shape, y.shape(), weight.shape()],
        )
    };
    if c_shape.len() < 2 || covariate_dimension <= 1 {
        return Err(broadcast_err());
    }
    let without_last = c_shape.split_last().unwrap().1;
    let outer_shape =
        broadcast_shapes([without_last, y.shape(), weight.shape()]).ok_or_else(broadcast_err)?;
    if outer_shape.last() == Some(&0) {
        return Ok(ArrayD::zeros(IxDyn(&outer_shape)).into_pyarray(py));
    }

    // Broadcast everything to at least 1-D outer space so `exact_chunks` has room for the
    // regression axes.
    let mut scalar_shape = outer_shape.clone();
    if scalar_shape.is_empty() {
        scalar_shape.push(1);
    }
    let mut cov_shape = scalar_shape.clone();
    cov_shape.push(covariate_dimension);

    // Align the rank of responses and weights with covariates (which has an extra `d` axis) so
    // that their chunks can be iterated in lockstep.
    let covariates = x.broadcast(IxDyn(&cov_shape)).unwrap();
    let responses = y
        .broadcast(IxDyn(&scalar_shape))
        .unwrap()
        .insert_axis(Axis(scalar_shape.len()));
    let weights = weight
        .broadcast(IxDyn(&scalar_shape))
        .unwrap()
        .insert_axis(Axis(scalar_shape.len()));

    // Each chunk is one regression; outer axes get size-1 placeholders.
    let mut cov_chunk = cov_shape;
    let mut scalar_chunk = scalar_shape;
    scalar_chunk.push(1);
    let cov_outer = cov_chunk.len() - 2;
    cov_chunk[..cov_outer].fill(1);
    scalar_chunk[..cov_outer].fill(1);

    let mut flat = Vec::new();
    let mut output_length: Option<usize> = None;
    // Not `Zip`: it may visit the chunks in any order, and `flat` is row-major.
    for (c, r, w) in izip!(
        covariates.exact_chunks(IxDyn(&cov_chunk)),
        responses.exact_chunks(IxDyn(&scalar_chunk)),
        weights.exact_chunks(IxDyn(&scalar_chunk)),
    ) {
        let result = partial_order_regression(
            &row_major(c),
            &row_major(r),
            &row_major(w),
            covariate_dimension,
            decreasing,
        )?;
        reconcile_length(&mut output_length, result.len())?;
        flat.extend(result);
    }

    let mut result_shape = outer_shape;
    result_shape.pop();
    result_shape.push(output_length.unwrap_or(0));
    Ok(ArrayD::from_shape_vec(IxDyn(&result_shape), flat)
        .unwrap()
        .into_pyarray(py))
}

/// The core panics on partially ordered regressions beyond this size.
fn check_partial_order_size(n: usize) -> PyResult<()> {
    if n > MAX_LOWER_SET_NODES {
        return Err(PyValueError::new_err(format!(
            "a partially ordered regression supports at most {MAX_LOWER_SET_NODES} distinct \
             points, got {n}"
        )));
    }
    Ok(())
}

/// Deduplicate a multidimensional covariate and run a partial-order regression on the result.
/// Returns one value for each unique row of `x`, in lexicographic order.
fn partial_order_regression(
    x: &[f64],
    y: &[f64],
    weight: &[f64],
    dimension: usize,
    decreasing: bool,
) -> PyResult<Vec<f64>> {
    let context = preprocess_uncensored(x, y, weight, &CovariateGroups::empty(dimension));
    let n_unique = context.x.len() / dimension;
    check_partial_order_size(n_unique)?;
    let edges = derive_transitive_reduction(&context.x, n_unique, dimension);

    let mut response_sums = vec![0.0; n_unique];
    for (r, w, i) in izip!(&context.y, &context.weight, &context.x_indices,) {
        response_sums[*i] += w * r;
    }
    debug_assert!(context.x_weight.iter().all(|&w| w > 0.0));
    let obs = izip!(response_sums, &context.x_weight).map(|(sum, &weight)| Observation {
        x: (),
        y: sum / weight,
        observed: (),
        weight,
    });

    let fit = match decreasing {
        false => partial_order::tonic_regression_pre_sorted::<Increasing, _, _>(
            obs,
            &edges,
            &Average::new(),
        ),
        true => partial_order::tonic_regression_pre_sorted::<Decreasing, _, _>(
            obs,
            &edges,
            &Average::new(),
        ),
    };
    if weight.iter().all(|&w| w > 0.0) {
        return Ok(fit);
    }

    // The preprocessing drops observations of weight zero, and with them the rows that have
    // no others. Evaluate the fit at every unique row, extending it as in the total order:
    // from the closest fitted rows below, or from the first level where there are none.
    let mut rows: Vec<_> = x.chunks_exact(dimension).collect();
    rows.sort_unstable_by(|l, r| lexicographic_cmp(l, r));
    rows.dedup();
    let [first, closest]: [fn(f64, f64) -> f64; 2] = match decreasing {
        false => [f64::min, f64::max],
        true => [f64::max, f64::min],
    };
    let first_level = fit
        .iter()
        .copied()
        .reduce(first)
        .expect("every regression has an observation with positive weight");
    let extended = rows
        .into_iter()
        .map(|row| {
            izip!(context.x.chunks_exact(dimension), &fit)
                .filter(|(fitted_row, _)| izip!(*fitted_row, row).all(|(f, r)| f <= r))
                .map(|(_, &value)| value)
                .reduce(closest)
                .unwrap_or(first_level)
        })
        .collect();
    Ok(extended)
}

/// Write the values yielded by `iter` into `out` in order; the iterator must yield at least
/// `out.len()` elements.
fn write_lane<I: IntoIterator<Item = f64>>(mut out: ArrayViewMut1<'_, f64>, iter: I) {
    let expected = out.len();
    let mut written = 0;
    for (slot, value) in out.iter_mut().zip(iter) {
        *slot = value;
        written += 1;
    }
    assert_eq!(
        written, expected,
        "a regression lane produced {written} fitted values but {expected} were expected"
    );
}

fn reconcile_length(output_length: &mut Option<usize>, this: usize) -> PyResult<()> {
    match *output_length {
        None => {
            *output_length = Some(this);
            Ok(())
        }
        Some(previous) if previous == this => Ok(()),
        Some(_) => Err(PyValueError::new_err(
            "not all regression results have the same length",
        )),
    }
}

/// Whether ndarray may view `array` in place: native byte order, an element-aligned data
/// pointer and element-aligned strides, as `ArrayView::from_shape_ptr` requires.
fn is_safe_view<T: Element, D>(array: &Bound<'_, PyArray<T, D>>) -> bool {
    let untyped = array.as_untyped();
    if untyped.dtype().is_native_byteorder() == Some(false) {
        return false;
    }
    let align = align_of::<T>();
    (array.data() as usize).is_multiple_of(align)
        && untyped
            .strides()
            .iter()
            .all(|stride| stride.unsigned_abs().is_multiple_of(align))
}

/// Borrow `array` for reading in the one memory layout the extension works with: native
/// byte order, element-aligned and C-contiguous.
///
/// Zero-copy when `array` already has that layout, which is the common case. Otherwise
/// NumPy's `require` materialises a copy that does, at the same dtype, whatever the input
/// is: Fortran-ordered (`df[cols].to_numpy()`, `X.T`), a strided or reversed slice, a
/// byte-swapped array, or an unaligned field view into a structured array — `y["time"]` of
/// a `[("time", "f8"), ("event", "?")]` record strides by the 9-byte record rather than by
/// the 8-byte field, and lands its elements on odd addresses.
fn readonly_aligned<'py, T: Element, D: Dimension>(
    array: &Bound<'py, PyArray<T, D>>,
) -> PyResult<PyReadonlyArray<'py, T, D>> {
    if is_safe_view(array) && array.is_c_contiguous() {
        return Ok(array.try_readonly()?);
    }
    let py = array.py();
    let copy = py
        .import("numpy")?
        .getattr("require")?
        .call1((array, T::get_dtype(py), ("A", "C")))?
        .cast_into::<PyArray<T, D>>()?;
    debug_assert!(is_safe_view(&copy) && copy.is_c_contiguous());
    Ok(copy.try_readonly()?)
}

/// Reject a masked array in which something is masked.
///
/// Masked elements are missing values, but the conversion to a plain array drops the mask
/// and keeps the values below it, typically a fill value such as -9999.
fn reject_masked(ob: &Bound<'_, PyAny>) -> PyResult<()> {
    // `MaskedArray` is a subclass of `ndarray`.
    if ob.cast::<PyUntypedArray>().is_err() {
        return Ok(());
    }
    let ma = ob.py().import("numpy")?.getattr("ma")?;
    if ma.call_method1("is_masked", (ob,))?.is_truthy()? {
        return Err(PyValueError::new_err(
            "masked values are not supported; drop or fill them first, e.g. with \
             `np.ma.compressed` or `np.ma.filled`",
        ));
    }
    Ok(())
}

/// Reject `datetime64` and `timedelta64` input.
///
/// NumPy's forced cast would turn either into raw unit counts — `[ns]` values around
/// 1.6e18, and `[h]` values 24 times the `[D]` values of the same durations — with no
/// trace of the unit in the fitted thresholds. Duck-typed on `.dtype.kind` so pandas
/// Series are caught before `asarray` hands their temporal array to the cast.
///
/// The cast does the same to each `np.datetime64` or `np.timedelta64` in an object array,
/// which is what NumPy makes of a list that mixes them with numbers.
fn reject_temporal(ob: &Bound<'_, PyAny>) -> PyResult<()> {
    let Ok(dtype) = ob.getattr("dtype") else {
        return Ok(());
    };
    let kind = dtype
        .getattr("kind")
        .and_then(|kind| kind.extract::<String>())
        .unwrap_or_default();
    if kind == "O" && ob.cast::<PyUntypedArray>().is_ok() {
        let numpy = ob.py().import("numpy")?;
        let temporal =
            (numpy.getattr("datetime64")?, numpy.getattr("timedelta64")?).into_pyobject(ob.py())?;
        // Not `flat`, which fails for more than 32 dimensions.
        for element in ob.call_method0("ravel")?.try_iter()? {
            let element = element?;
            if element.is_instance(&temporal)? {
                return reject_temporal(&element);
            }
        }
    }
    if kind == "M" || kind == "m" {
        return Err(PyValueError::new_err(format!(
            "{} input is not supported; pass numbers in an explicit unit instead, e.g. \
             `t / np.timedelta64(1, \"D\")` for durations in days (subtract a reference \
             date first for datetime64)",
            dtype.str()?
        )));
    }
    Ok(())
}

/// `numpy.asarray(ob, dtype)`, where NumPy chooses the dtype if it is `None`.
fn asarray<'py>(
    ob: &Bound<'py, PyAny>,
    dtype: Option<Bound<'py, PyArrayDescr>>,
) -> PyResult<Bound<'py, PyUntypedArray>> {
    static ASARRAY: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
    let asarray = ASARRAY.import(ob.py(), "numpy", "asarray")?;
    Ok(asarray.call1((ob, dtype))?.cast_into()?)
}

/// The NumPy array that `numpy.asarray` makes of an array-like argument, at a dtype of
/// NumPy's choice, after rejecting what a cast to numbers would misread.
fn to_ndarray<'py>(ob: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyUntypedArray>> {
    reject_temporal(ob)?;
    if let Ok(array) = ob.cast_exact::<PyUntypedArray>() {
        return Ok(array.clone());
    }
    reject_masked(ob)?;
    let array = asarray(ob, None)?;
    // Lists and `DataFrame`s have no dtype to check before.
    reject_temporal(&array)?;
    Ok(array)
}

/// Reject an argument that is not 1-D, by its name.
///
/// [`AlignedArray`] rejects it too, but knows no name. pyo3 adds one to the errors of the
/// arguments it extracts itself, so this is for those extracted in a function's body.
fn ensure_1d(name: &str, array: &Bound<'_, PyUntypedArray>) -> PyResult<()> {
    if array.ndim() != 1 {
        return Err(PyValueError::new_err(format!(
            "{name} should be 1-dimensional, got an array with {} dimensions",
            array.ndim(),
        )));
    }
    Ok(())
}

/// A NumPy array argument in the one memory layout the extension works with.
///
/// Extracts array-likes through [`to_ndarray`], casts them to `T` as NumPy does, and then
/// guarantees native byte order, element alignment and C-contiguity through
/// [`readonly_aligned`]. Every array argument of the extension is received as this type,
/// so no code path can hand ndarray an unaligned pointer, and none sees memory in any
/// order but row-major.
///
/// Not `PyArrayLike<T, D, AllowTypeChange>`: for a 1-D target that iterates the argument
/// before it tries NumPy, and iterating a `DataFrame` yields its column labels.
#[repr(transparent)]
struct AlignedArray<'py, T: Element, D: Dimension>(PyReadonlyArray<'py, T, D>);

type AlignedArray1<'py, T> = AlignedArray<'py, T, Ix1>;
type AlignedArray2<'py, T> = AlignedArray<'py, T, Ix2>;
type AlignedArrayDyn<'py, T> = AlignedArray<'py, T, IxDyn>;

impl<'py, T: Element, D: Dimension> Deref for AlignedArray<'py, T, D> {
    type Target = PyReadonlyArray<'py, T, D>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl<'py, T, D> FromPyObject<'_, 'py> for AlignedArray<'py, T, D>
where
    T: Element + 'py,
    D: Dimension + 'py,
{
    type Error = PyErr;

    fn extract(ob: Borrowed<'_, 'py, PyAny>) -> PyResult<Self> {
        let array = to_ndarray(&ob)?;
        if array.dtype().kind() == b'c' {
            // The cast would drop the imaginary parts, with no more than a warning.
            return Err(PyTypeError::new_err("complex numbers are not supported"));
        }
        ensure_supported_ndim("the array", array.ndim())?;
        if let Some(expected) = D::NDIM
            && array.ndim() != expected
        {
            return Err(PyValueError::new_err(format!(
                "expected a {expected}-dimensional array, got an array with {} dimensions",
                array.ndim(),
            )));
        }
        let array = array.into_any();
        if let Ok(array) = array.cast::<PyArray<T, D>>() {
            return Ok(Self(readonly_aligned(array)?));
        }
        let array = asarray(&array, Some(T::get_dtype(ob.py())))?;
        Ok(Self(readonly_aligned(&array.extract()?)?))
    }
}

/// Reject arrays that rust-numpy panics on: it supports 32 dimensions, NumPy 2 allows 64.
fn ensure_supported_ndim(what: &str, ndim: usize) -> PyResult<()> {
    if ndim > 32 {
        return Err(PyValueError::new_err(format!(
            "at most 32 dimensions are supported, but {what} has {ndim}"
        )));
    }
    Ok(())
}

/// Compute the NumPy-style broadcast shape of several shapes.
///
/// Returns `None` if the shapes are not broadcast-compatible.
fn broadcast_shapes<const M: usize>(shapes: [&[usize]; M]) -> Option<Vec<usize>> {
    if shapes.is_empty() {
        return Some(Vec::new());
    }

    fn broadcast_two(a: &[usize], b: &[usize]) -> Option<Vec<usize>> {
        let ndim = a.len().max(b.len());
        let mut shape = Vec::with_capacity(ndim);
        for i in 0..ndim {
            let da = if i + a.len() >= ndim {
                a[i + a.len() - ndim]
            } else {
                1
            };
            let db = if i + b.len() >= ndim {
                b[i + b.len() - ndim]
            } else {
                1
            };
            match (da, db) {
                (x, y) if x == y => shape.push(x),
                (1, y) => shape.push(y),
                (x, 1) => shape.push(x),
                _ => return None,
            }
        }
        Some(shape)
    }

    let mut result = shapes[0].to_vec();
    for &shape in &shapes[1..] {
        result = broadcast_two(&result, shape)?;
    }
    Some(result)
}

/// Time-axis element types accepted by [`kaplan_meier`].
///
/// Abstracts the total-order comparison used by the algorithm: floats use
/// [`f64::total_cmp`] / [`f32::total_cmp`] (NaN-safe), integers use [`Ord::cmp`].
trait TimeValue: Element + Copy + PartialEq + 'static {
    fn total_cmp(&self, other: &Self) -> Ordering;

    /// Turn -0.0 into 0.0: `total_cmp` tells them apart, while `==` does not.
    fn canonical(self) -> Self;
}

macro_rules! impl_time_value_float {
    ($($t:ty),+ $(,)?) => {$(
        impl TimeValue for $t {
            #[inline]
            fn total_cmp(&self, other: &Self) -> Ordering {
                <$t>::total_cmp(self, other)
            }

            #[inline]
            fn canonical(self) -> Self {
                self + 0.0
            }
        }
    )+};
}

macro_rules! impl_time_value_int {
    ($($t:ty),+ $(,)?) => {$(
        impl TimeValue for $t {
            #[inline]
            fn total_cmp(&self, other: &Self) -> Ordering {
                Ord::cmp(self, other)
            }

            #[inline]
            fn canonical(self) -> Self {
                self
            }
        }
    )+};
}

impl_time_value_float!(f32, f64);
impl_time_value_int!(i8, i16, i32, i64, u8, u16, u32, u64);

fn kaplan_meier_jumps<T: TimeValue>(
    y: ArrayView1<'_, T>,
    y_observed: ArrayView1<'_, bool>,
    weight: Option<ArrayView1<'_, f64>>,
) -> Vec<(T, f64)> {
    match weight {
        Some(weights) => {
            let y: Vec<T> = y.iter().map(|time| time.canonical()).collect();
            let order = argsort_indices_unstable_by::<Increasing, _>(
                // Sort event times before censoring times.
                |a, b| {
                    y[a].total_cmp(&y[b])
                        .then(y_observed[a].cmp(&y_observed[b]).reverse())
                },
                // Zero-weight observations are never at risk and have no jump.
                (0..y.len()).filter(|&i| weights[i] > 0.0).collect(),
            );
            // The weight at risk from each position on. Summed from the end, because
            // subtracting from the total leaves a rounding residue after the last group.
            let mut at_risk = vec![0.0; order.len() + 1];
            for (position, &i) in order.iter().enumerate().rev() {
                at_risk[position] = at_risk[position + 1] + weights[i];
            }
            order
                .chunk_by(|&i, &j| y[i] == y[j] && y_observed[i] == y_observed[j])
                .scan((1.0, 0), |(s, start), group| {
                    let end = *start + group.len();
                    let head = group[0];
                    let time = y[head];
                    let event = y_observed[head];

                    let jump = event.then(|| {
                        *s *= at_risk[end] / at_risk[*start];
                        (time, *s)
                    });
                    *start = end;
                    Some(jump)
                })
                .flatten()
                .collect()
        }
        None => {
            let mut sample: Vec<(T, bool)> = izip!(y, y_observed)
                .map(|(time, &event)| (time.canonical(), event))
                .collect();
            // Sort event times before censoring times.
            sample.sort_unstable_by(|(a, a_observed), (b, b_observed)| {
                a.total_cmp(b).then(b_observed.cmp(a_observed))
            });
            sample
                .chunk_by(|a, b| a == b)
                .scan((1.0, sample.len()), |(s, total_count), group| {
                    let (time, event) = group[0];

                    let jump = event.then(|| {
                        *s *= (*total_count - group.len()) as f64 / *total_count as f64;
                        (time, *s)
                    });
                    *total_count -= group.len();
                    Some(jump)
                })
                .flatten()
                .collect()
        }
    }
}

/// Extract an event indicator, accepting only boolean arrays and numeric arrays
/// whose values are all 0 or 1.
///
/// A plain `AllowTypeChange` cast to `bool` would turn any nonzero value — a
/// `2` from a 1/2 status coding, a `NaN`, any non-empty string — into an
/// observed event without a word, and a 1 = censored / 2 = event coding would
/// then fit as if nothing were censored.
fn extract_event_indicator<'py>(
    y_observed: &Bound<'py, PyAny>,
) -> PyResult<AlignedArray1<'py, bool>> {
    let array = to_ndarray(y_observed)?;
    ensure_1d("y_observed", &array)?;
    match array.dtype().kind() {
        // Any nonzero byte is True to NumPy, and `.view(bool)` or `np.frombuffer` can put
        // one other than 1 in the buffer. A Rust `bool` must be 0 or 1, so compare the
        // bytes instead of borrowing them.
        b'b' => array
            .call_method1("view", ("uint8",))?
            .rich_compare(0, CompareOp::Ne)?
            .extract(),
        b'i' | b'u' | b'f' => {
            let values: AlignedArray1<f64> = array.extract()?;
            if values.as_array().iter().any(|&v| v != 0.0 && v != 1.0) {
                return Err(PyValueError::new_err(
                    "y_observed must contain only 0/1 or boolean values",
                ));
            }
            array.extract()
        }
        _ => Err(PyValueError::new_err(
            "y_observed must be a boolean or 0/1 numeric array",
        )),
    }
}

/// Resolve a right-censored outcome into its time and event-indicator arrays.
///
/// Parameters
/// ----------
/// y : array_like, shape (n,)
///     Either the times alone, or a structured array with two fields — a
///     boolean event indicator and a numeric time, in either order and under
///     any names, e.g. ``[("time", "f8"), ("event", "?")]`` or the
///     scikit-survival convention ``[("event", "?"), ("time", "f8")]``.
/// y_observed : array_like, shape (n,), optional
///     Event indicators accompanying a plain ``y``. Must be omitted when ``y``
///     is a structured array, which carries its own.
///
/// Returns
/// -------
/// (y, y_observed)
///     The time array and the event indicator, the latter ``None`` when neither
///     input supplied one. For a structured ``y`` both are field views into it;
///     otherwise the arguments are returned unchanged.
///
/// Raises
/// ------
/// ValueError
///     If a structured ``y`` does not consist of exactly one boolean and one
///     numeric field, or is accompanied by ``y_observed``.
#[pyfunction(signature = (y, y_observed=None))]
fn split_censored_outcome<'py>(
    y: &Bound<'py, PyAny>,
    y_observed: Option<Bound<'py, PyAny>>,
) -> PyResult<(Bound<'py, PyAny>, Option<Bound<'py, PyAny>>)> {
    let Ok(array) = y.cast::<PyUntypedArray>() else {
        return Ok((y.clone(), y_observed));
    };
    let dtype = array.dtype();
    let Some(names) = dtype.names() else {
        return Ok((y.clone(), y_observed));
    };
    let unsupported = |detail: String| {
        PyValueError::new_err(format!(
            "y is a structured array with fields {names:?}; expected exactly two fields, \
             a boolean event indicator and a numeric time, but {detail}"
        ))
    };
    if names.len() != 2 {
        return Err(unsupported(format!("found {} field(s)", names.len())));
    }
    let fields = names
        .iter()
        .map(|name| dtype.get_field(name).map(|(field, _offset)| field))
        .collect::<PyResult<Vec<_>>>()?;
    let is_numeric =
        |field: &Bound<'_, numpy::PyArrayDescr>| matches!(field.kind(), b'i' | b'u' | b'f');
    let (time, event) = match (fields[0].kind(), fields[1].kind()) {
        (_, b'b') if is_numeric(&fields[0]) => (&names[0], &names[1]),
        (b'b', _) if is_numeric(&fields[1]) => (&names[1], &names[0]),
        _ => {
            let mut detail = format!(
                "the fields are {}: {} and {}: {}",
                names[0],
                fields[0].str()?,
                names[1],
                fields[1].str()?,
            );
            if fields.iter().all(is_numeric) {
                detail.push_str(
                    "; store the event indicator as a boolean field, or pass the time and \
                     indicator fields separately as y and y_observed",
                );
            } else if fields
                .iter()
                .any(|field| matches!(field.kind(), b'M' | b'm'))
            {
                detail.push_str(
                    "; datetime64/timedelta64 times are not supported, store them as \
                     numbers in an explicit unit, e.g. `t / np.timedelta64(1, \"D\")`",
                );
            }
            return Err(unsupported(detail));
        }
    };
    if y_observed.is_some() {
        return Err(PyValueError::new_err(format!(
            "y_observed must be omitted when y is a structured array; \
             y already carries the event indicator in its {event:?} field"
        )));
    }
    Ok((y.get_item(time)?, Some(y.get_item(event)?)))
}

/// Compute the (weighted) Kaplan-Meier estimator of a right-censored sample.
///
/// Parameters
/// ----------
/// y : array_like, shape (n,)
///     Event or censoring times: ``float32``, ``float64`` or any 8- to 64-bit
///     integer dtype, in either byte order; NaN is rejected. May also be a
///     structured array holding both the times and the event indicators, as
///     described for ``IDR``; ``y_observed`` is then omitted.
/// y_observed : array_like, shape (n,), optional
///     Event indicators: ``True``/``1`` for an observed event, ``False``/``0``
///     for a right-censored observation. Must be a boolean array or a
///     numeric array containing only 0 and 1. Required unless ``y`` is a
///     structured array.
/// weight : array_like, shape (n,), optional
///     Non-negative, finite observation weights. Default is equal weights.
///
/// Returns
/// -------
/// times : numpy.ndarray
///     The sorted distinct event times at which the survival curve jumps,
///     with the same dtype as ``y``, in native byte order.
/// survival : numpy.ndarray
///     The Kaplan-Meier survival probabilities just after each time in
///     ``times``.
#[allow(clippy::type_complexity)]
#[pyfunction(
    signature = (
        y,
        y_observed=None,
        weight=None,
    )
)]
fn kaplan_meier<'py>(
    py: Python<'py>,
    y: &Bound<'py, PyAny>,
    y_observed: Option<Bound<'py, PyAny>>,
    weight: Option<AlignedArray1<'py, f64>>,
) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyArray1<f64>>)> {
    let (y, y_observed) = split_censored_outcome(y, y_observed)?;
    let Some(y_observed) = y_observed else {
        return Err(PyValueError::new_err(
            "y_observed is required unless y is a structured array carrying the event indicator",
        ));
    };

    // Normalize the input into a numpy array without coercing its dtype, so
    // the returned event-time array can match the dtype of `y`.
    let mut y_array = to_ndarray(&y)?;
    ensure_1d("y", &y_array)?;
    // Every dtype check below compares with a native dtype.
    if y_array.dtype().is_native_byteorder() == Some(false) {
        let native = y_array.dtype().call_method1("newbyteorder", ("=",))?;
        y_array = y_array.call_method1("astype", (native,))?.cast_into()?;
    }
    let (y_dtype, n) = (y_array.dtype(), y_array.len());
    if y_dtype.is_equiv_to(&dtype::<f64>(py)) || y_dtype.is_equiv_to(&dtype::<f32>(py)) {
        // NaN is not a meaningful event time; the sort below would silently
        // place it last and emit it as a jump.
        let as_f64: AlignedArray1<f64> = y_array.extract()?;
        if as_f64.as_array().iter().any(|v| v.is_nan()) {
            return Err(PyValueError::new_err("y must not contain NaN values"));
        }
    }

    let y_observed = extract_event_indicator(&y_observed)?;

    if y_observed.len() != n || weight.as_ref().is_some_and(|w| w.len() != n) {
        return Err(PyValueError::new_err(
            "all arguments should be array-like with the same length",
        ));
    }
    if let Some(w) = weight.as_ref()
        && !w.as_array().iter().all(|&w| w >= 0.0 && w.is_finite())
    {
        return Err(PyValueError::new_err(
            "weights should be nonnegative and finite",
        ));
    }

    let y_observed_view = y_observed.as_array();
    let weight_view = weight.as_ref().map(|w| w.as_array());

    fn run<'py, T: TimeValue>(
        py: Python<'py>,
        y_array: Bound<'py, PyUntypedArray>,
        y_observed: ArrayView1<'_, bool>,
        weight: Option<ArrayView1<'_, f64>>,
    ) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyArray1<f64>>)> {
        let typed: Bound<'py, PyArray1<T>> = y_array.into_any().cast_into()?;
        let readonly = readonly_aligned(&typed)?;
        let jumps = kaplan_meier_jumps::<T>(readonly.as_array(), y_observed, weight);
        let (times, survival): (Vec<T>, Vec<f64>) = jumps.into_iter().unzip();
        Ok((
            PyArray1::from_vec(py, times).into_any(),
            PyArray1::from_vec(py, survival),
        ))
    }

    macro_rules! dispatch {
        ($($T:ty),+ $(,)?) => {$(
            if y_dtype.is_equiv_to(&dtype::<$T>(py)) {
                return run::<$T>(py, y_array, y_observed_view, weight_view);
            }
        )+};
    }

    dispatch!(f64, f32, i64, i32, i16, i8, u64, u32, u16, u8);

    Err(PyValueError::new_err(format!(
        "unsupported dtype for y: {}",
        y_dtype.str()?,
    )))
}

mod park;

/// Fit the pointwise constrained nonparametric maximum likelihood estimator of
/// stochastically ordered survival functions (Park, Taylor & Kalbfleisch, 2012).
///
/// Observations are grouped by their closest value in ``centers``. The fit assumes
/// that ``y`` is stochastically *decreasing* in ``x``, like ``IDR`` with
/// ``decreasing=True`` and opposite to the default of ``IDR``; pass ``-x`` for an
/// increasing relation.
///
/// Parameters
/// ----------
/// x : array_like, shape (n,)
///     Covariate values. Must be finite.
/// y : array_like, shape (n,)
///     Event or censoring times; NaN is rejected. May also be a structured array
///     holding both the times and the event indicators, as described for ``IDR``;
///     ``y_observed`` is then omitted.
/// y_observed : array_like, shape (n,)
///     True (or 1) marks an event, False (or 0) a censored observation. Required
///     unless ``y`` is a structured array.
/// centers : array_like, shape (k,), optional
///     Finite, strictly increasing group centers. Centers that attract no
///     observation are dropped. By default, evenly spaced quantiles of ``x``, their
///     number following from a rule-of-thumb bandwidth.
/// epsilon : float, default 1e-4
///     Positive tolerance of the bisections, on the scale of the log survival
///     probability.
/// parallel : bool, default False
///     Whether to process the times in parallel.
///
/// Returns
/// -------
/// cdf : ndarray, shape (n_centers, n_times)
///     Estimated CDFs. A row is NaN after the last observation of its group, unless
///     it has reached one by then.
/// centers : ndarray, shape (n_centers,)
///     The centers that have observations.
/// times : ndarray, shape (n_times,)
///     Times at which the estimate can change: the event times, and the smallest
///     float above each censoring time.
#[allow(clippy::type_complexity)]
#[pyfunction(
    signature = (
        x,
        y,
        y_observed = None,
        centers = None,
        epsilon = 1e-4,
        parallel = false,
    )
)]
fn fit_park<'py>(
    py: Python<'py>,
    x: AlignedArray1<'py, f64>,
    y: &Bound<'py, PyAny>,
    y_observed: Option<Bound<'py, PyAny>>,
    centers: Option<AlignedArray1<'py, f64>>,
    epsilon: f64,
    parallel: bool,
) -> PyResult<(
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
)> {
    let (y, y_observed) = split_censored_outcome(y, y_observed)?;
    let Some(y_observed) = y_observed else {
        return Err(PyValueError::new_err(
            "y_observed is required unless y is a structured array carrying the event indicator",
        ));
    };
    let y = to_ndarray(&y)?;
    ensure_1d("y", &y)?;
    let y: AlignedArray1<'py, f64> = y.extract()?;
    let y_observed = extract_event_indicator(&y_observed)?;

    if y.len() != x.len() || y_observed.len() != x.len() {
        return Err(PyValueError::new_err(
            "x, y and y_observed should have the same length",
        ));
    }
    if x.is_empty() {
        return Err(PyValueError::new_err(
            "at least one observation is required",
        ));
    }
    if x.as_array().iter().any(|v| !v.is_finite()) {
        return Err(PyValueError::new_err("x must contain only finite values"));
    }
    if y.as_array().iter().any(|v| v.is_nan()) {
        return Err(PyValueError::new_err("y must not contain NaN values"));
    }
    if let Some(centers) = &centers {
        let centers = centers.as_array();
        if centers.is_empty()
            || centers.iter().any(|v| !v.is_finite())
            || centers
                .iter()
                .zip(centers.iter().skip(1))
                .any(|(a, b)| a >= b)
        {
            return Err(PyValueError::new_err(
                "centers must be nonempty, finite and strictly increasing",
            ));
        }
    }
    if !(epsilon.is_finite() && epsilon > 0.0) {
        return Err(PyValueError::new_err("epsilon must be positive and finite"));
    }

    let covariate = row_major(x.as_array());
    let response = row_major(y.as_array());
    let observed = row_major(y_observed.as_array());
    let maybe_centers = centers
        .as_ref()
        .map(|centers| row_major(centers.as_array()));

    let ParkFitResult {
        fit,
        bucket_centers,
        times,
    } = park::fit_park(
        &covariate,
        &response,
        &observed,
        maybe_centers.as_deref(),
        epsilon,
        parallel,
    );

    Ok((
        PyArray1::from_vec(py, fit)
            .reshape((bucket_centers.len(), times.len()))
            .unwrap(),
        PyArray1::from_vec(py, bucket_centers),
        PyArray1::from_vec(py, times),
    ))
}

/// The elements of `view` as one contiguous slice in logical (row-major) order: the flat
/// counterpart of ndarray's `as_standard_layout`.
///
/// Every flat slice the core receives is made here. The slice borrows the memory when that
/// is laid out row-major, as every [`AlignedArray`] and each of its rows is, and is a copy
/// otherwise, as for a view the extension broadcasts itself.
fn row_major<A: Clone, D: Dimension>(view: ArrayView<A, D>) -> Cow<[A]> {
    match view.to_slice() {
        Some(slice) => Cow::Borrowed(slice),
        None => Cow::Owned(view.iter().cloned().collect()),
    }
}

/// Isotonic distributional regression (IDR) is a powerful nonparametric technique
/// for the estimation of distributions of a binary or numeric response variable
/// conditional on numeric or ordinal covariates. IDR assumes that there is a
/// monotone relationship between the response variable and the covariates, where
/// the partial order on the covariate space can be specified by the user, and has
/// no tuning parameters. It can be used to generate calibrated probabilistic
/// weather forecasts from ensemble forecasts and observations, and serve as a
/// benchmark in many other prediction problems.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<IDR>()?;
    m.add_function(wrap_pyfunction!(isotonic_regression, m)?)?;
    m.add_function(wrap_pyfunction!(kaplan_meier, m)?)?;
    m.add_function(wrap_pyfunction!(fit_park, m)?)?;
    m.add_function(wrap_pyfunction!(split_censored_outcome, m)?)?;
    Ok(())
}
