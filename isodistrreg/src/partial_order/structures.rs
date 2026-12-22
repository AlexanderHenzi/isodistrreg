use crate::Float;
use crate::error::Error;
use crate::partial_order::prediction::Interpolation;
use crate::partial_order::preprocessing::{
    preprocess_censored, preprocess_uncensored, unify_group_orders, validate,
};
use crate::partial_order::routines::{marginal_cdf, marginal_kaplan_meier};
use crate::partial_order::{MAX_LOWER_SET_NODES, censored, uncensored};
use crate::routines::transpose;
use crate::structures::StochasticOrder;
use crate::{
    CovariateInterpolator, Decreasing, Increasing, IntoCdfIterator,
    IsotonicDistributionalRegressionFit, ProgressTracker,
};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::fmt::Display;
use std::mem;
use std::str::FromStr;

/// A computed IDR solution that can be used to make distributional predictions.
///
/// `X` and `Y` are the precision of covariate and response/threshold values respectively.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Fit<X: Float, Y: Float> {
    /// Whether the fit is increasing (i.e., nondecreasing) w.r.t. the covariate ordering.
    pub increasing: bool,

    /// For each covariate, the estimated distribution.
    ///
    /// These values will be interpolated when predicting a CDF for an unseen value.
    ///
    /// Represents a covariate-major matrix with in each minor index a CDF value for the
    /// corresponding threshold. CDF values are **f32** — matching the total-order convention.
    /// The solver runs in f64 internally; we downcast at the algorithm output boundary.
    pub cdfs: Vec<f32>,
    /// Global average CDF, disregarding completely the covariates.
    ///
    /// Used as a prediction for covariates that are incomparable to any of the others.
    pub global_cdf: Vec<f32>,

    /// Which dimensions of the covariate are equivalent?
    ///
    /// Used to transform the newly provided covariate to a quantity of the same dimension with
    /// which ordering can be determined through component-wise comparisons only as a pre-processing
    /// step.
    pub covariate_groups: CovariateGroups,
    /// Unique covariate values.
    ///
    /// Are used to determine the order constraints against unseen data. These have already been
    /// "unified" in terms of the ordering relation on the different groups by `unify_group_orders`,
    /// which other covariates need to be converted by also before prediction.
    ///
    /// Represents a covariate-major matrix.
    pub covariates: Vec<X>,
    /// Indices of which covariates are below which others.
    ///
    /// Together with the raw covariates, these are used to place unseen covariates in the partial
    /// order graph.
    pub ordering_info: OrderingInfo,

    /// Unique thresholds sorted from low to high.
    pub thresholds: Vec<Y>,
    /// How well the numerical solve worked.
    pub quality_indicators: QualityIndicators,
}

/// Default absolute tolerance on the solver's primal and dual residuals.
pub const DEFAULT_EPS_ABS: f64 = 1e-5;
/// Default relative tolerance, applied to each residual's own scale.
pub const DEFAULT_EPS_REL: f64 = 1e-5;
/// Default cap on solver iterations per threshold.
pub const DEFAULT_MAX_ITER: u32 = 10_000;

/// Settings for the quadratic programs solved on the partial-order path.
///
/// The solver stops when both residuals are within tolerance:
///
/// ```text
///     ||A u - z||_inf      <= eps_abs + eps_rel * max(||A u||_inf, ||z||_inf)
///     ||u + q + A^T y||_inf <= eps_abs + eps_rel * max(||u||_inf, ||A^T y||_inf, ||q||_inf)
/// ```
///
/// so `eps_abs` bounds the residuals outright and `eps_rel` scales that bound by the size
/// of the quantities being differenced. Loosening either trades accuracy for iterations.
/// The penalty parameter and over-relaxation are tuned internally and are not exposed.
///
/// The tolerances bound these residuals, not the error in the CDFs. Under the stochastic
/// dominance order the two are of similar size. Under the hazard rate order, constraints
/// involve ratios of survivals, and a small residual allows for a larger error where a survival
/// is small: with the default settings, CDF values can be off by a few 1e-3 in a fit that
/// converged, and by a few 1e-2 if the weights are very unequal. Decrease both `eps_abs` and
/// `eps_rel` for more accuracy, possibly with a larger `max_iter`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolverSettings {
    /// Log per-threshold residuals to stderr.
    pub verbose: bool,
    /// Absolute residual tolerance.
    pub eps_abs: f64,
    /// Relative residual tolerance.
    pub eps_rel: f64,
    /// Iteration cap per threshold. Exceeding it lowers the reported
    /// [`QualityIndicators::convergence_fraction`] rather than failing the fit.
    pub max_iter: u32,
}

impl Default for SolverSettings {
    fn default() -> Self {
        Self {
            verbose: false,
            eps_abs: DEFAULT_EPS_ABS,
            eps_rel: DEFAULT_EPS_REL,
            max_iter: DEFAULT_MAX_ITER,
        }
    }
}

impl SolverSettings {
    #[must_use]
    pub fn verbose(mut self, value: bool) -> Self {
        self.verbose = value;
        self
    }
    #[must_use]
    pub fn eps_abs(mut self, value: f64) -> Self {
        self.eps_abs = value;
        self
    }
    #[must_use]
    pub fn eps_rel(mut self, value: f64) -> Self {
        self.eps_rel = value;
        self
    }
    #[must_use]
    pub fn max_iter(mut self, value: u32) -> Self {
        self.max_iter = value;
        self
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Config {
    /// Settings for the quadratic-program solver.
    pub solver_settings: SolverSettings,
}

/// Data structures needed in the `find_neighbors` method.
///
/// Initialize with a small size and hope it doesn't grow to the number of covariates.
pub struct PredictionWorkspace {
    pub stack: Vec<NodeID>,
    pub visited: HashSet<NodeID>,
    pub found: HashSet<NodeID>,
}
impl PredictionWorkspace {
    #[must_use]
    pub fn new() -> Self {
        Self {
            stack: Vec::new(),
            visited: HashSet::new(),
            found: HashSet::new(),
        }
    }
}
impl Default for PredictionWorkspace {
    fn default() -> Self {
        Self::new()
    }
}

impl<X: Float, Y: Float> IsotonicDistributionalRegressionFit for Fit<X, Y> {
    type X = X;
    type Y = Y;
    type XInput<'a> = &'a [X];
    type CovariateOrder = CovariateGroups;
    type Config = Config;

    /// Compute the multivariate IDR.
    ///
    /// # Arguments
    ///
    /// The number of observations is `n` and the dimension of their covariates is `p`.
    ///
    /// - `x`: The covariates, as a row-major `n x p` matrix with a row for each observation.
    /// - `y`: The `n` responses.
    /// - `y_observed`: For each response, whether it was observed (`true`) or right-censored
    ///   (`false`). `None` means that all were observed. Censoring is not supported in combination
    ///   with the hazard rate order, or with more than [`MAX_LOWER_SET_NODES`] distinct covariates.
    /// - `sample_weight`: The `n` nonnegative weights, all equal if `None`. Observations with zero
    ///   weight are dropped.
    /// - `covariate_order`: The groups of columns of `x` that are compared together and the partial
    ///   order for each of them, see [`CovariateGroups::parse`]. Ungrouped columns are compared
    ///   individually.
    /// - `response_order`: The stochastic order between the CDFs of comparable covariates.
    /// - `decreasing`: Whether the distributions decrease instead of increase in the covariate.
    /// - `config`: Settings of the solver for uncensored responses.
    /// - `progress`: Is notified after each threshold.
    ///
    /// # Details
    ///
    /// - The columns in each group are transformed such that a component-wise comparison gives the
    ///   order of the group: sorted decreasingly for [`PartialOrder::StochasticDominance`], followed
    ///   by a cumulative sum for [`PartialOrder::IncreasingConvexOrder`].
    /// - Duplicate rows are aggregated. For each unique row `j`, all responses `y_j` and the sum of
    ///   weights `w_j` are kept.
    /// - The component-wise order on the unique rows is reduced to its cover relations (a transitive
    ///   reduction) to keep the constraint set small.
    ///
    /// Without censoring, each threshold `z` in the unique responses, except the last one, is a
    /// quadratic program.
    ///
    /// - Under the stochastic dominance order, this is
    ///   min 1/2 x' P x + q' x s.t. A x >= 0
    ///   where `P = diag(w_j)` and `q_j = -w_j * F_j(z)` with `F_j(z)` the empirical CDF of the
    ///   responses attached to row j at threshold z. Consecutive solves are warm started.
    /// - Under the hazard rate order, `x` is the survival function and the constraints are on the
    ///   ratios of the survivals at `z` and at the previous threshold, so these depend on the
    ///   previous solution.
    /// - Solutions are clamped to [0, 1], and made exactly monotone in both the threshold and the
    ///   covariate direction (a per-threshold sweep along the cover edges plus a clip against the
    ///   previous threshold's row).
    ///
    /// With censored responses, thresholds are the unique uncensored responses, and the fit is an
    /// exact min-max formula over the recursively clipped Kaplan-Meier estimators of sets of
    /// covariates. The solver enumerates the lower sets of the covariates, so the run time grows
    /// quickly with the number of covariates that are incomparable to each other: a few hundred
    /// covariates in a (near) total order are feasible, but only a few dozen in an arbitrary order.
    ///
    /// # Returns
    ///
    /// The [`Fit`], with a CDF value for each unique covariate and threshold in [`Fit::cdfs`]. Its
    /// [`Fit::quality_indicators`] have the largest violation of monotonicity that was repaired, and
    /// the fraction of thresholds for which the solver converged.
    ///
    /// If all observations are dropped or censored, the fit has no thresholds.
    ///
    /// # Examples
    ///
    /// ```rust
    /// // Two exchangeable covariates in one group using SD order (sort rows decreasing).
    /// // We create four observations, two unique covariate rows after SD-preparation.
    /// use isodistrreg::partial_order::{CovariateGroups, Config, Fit, PartialOrder};
    /// use isodistrreg::{Increasing, IsotonicDistributionalRegressionFit, NoProgress, StochasticOrder};
    ///
    /// let covariates = vec![
    ///     0.2, 0.6, // row 0
    ///     0.6, 0.2, // row 1  -> same multiset as row 0, SD-sorted both become [0.6,0.2]
    ///     0.9, 0.8, // row 2
    ///     0.8, 0.9, // row 3  -> same multiset as row 2, SD-sorted both become [0.9,0.8]
    /// ];
    /// let responses = vec![0.0, 1.0, 0.5, 0.6];
    /// let weights   = vec![1.0; 4];
    /// // both predictors in the same group
    /// let covariate_order = CovariateGroups::parse([("sd", [0, 1])], 2).unwrap();
    ///
    /// let fit = Fit::fit(
    ///     &covariates,
    ///     &responses,
    ///     None,
    ///     Some(weights).as_deref(),
    ///     covariate_order,
    ///     StochasticOrder::StochasticDominance,
    ///     false,
    ///     Config::default(),
    ///     &NoProgress,
    /// ).unwrap();
    ///
    /// // Two unique covariate rows remain; CDF columns equals unique thresholds count.
    /// assert_eq!(fit.covariates.len(), 2 * 2);
    /// assert_eq!(fit.cdfs.len(), 2 * 4);
    ///
    /// let expected = [
    ///     0.5, 0.5, 0.75, 1.0,
    ///     0.0, 0.5, 0.75, 1.0,
    /// ];
    /// for (realized, expected) in fit.cdfs.into_iter().zip(expected.into_iter()) {
    ///     assert!((realized - expected).abs() < 1e-3);
    /// }
    /// ```
    fn fit<W: Float>(
        x: &[X],
        y: &[Y],
        y_observed: Option<&[bool]>,
        sample_weight: Option<&[W]>,
        covariate_order: Self::CovariateOrder,
        response_order: StochasticOrder,
        decreasing: bool,
        config: Self::Config,
        progress: &dyn ProgressTracker,
    ) -> Result<Self, Error> {
        let n = validate(x, y, y_observed, sample_weight, &covariate_order)?;

        let mut weight_allocation = None;
        let weight_to_use = sample_weight.unwrap_or_else(|| {
            weight_allocation = Some(vec![W::one(); n]);
            weight_allocation.as_deref().unwrap()
        });

        let uncensored_case = |covariate_order| -> Self {
            let mut algorithm_context =
                preprocess_uncensored(x, y, weight_to_use, &covariate_order);
            if algorithm_context.thresholds.is_empty() {
                // Every observation was dropped as zero-weight: nothing to fit — the
                // empty fit (sub-CDF ≡ 0 everywhere).
                return Fit {
                    increasing: !decreasing,
                    cdfs: Vec::with_capacity(0),
                    global_cdf: Vec::with_capacity(0),

                    covariate_groups: covariate_order,
                    covariates: Vec::with_capacity(0),
                    ordering_info: OrderingInfo::empty(),

                    thresholds: Vec::with_capacity(0),
                    quality_indicators: QualityIndicators {
                        precision: 0.0,
                        convergence_fraction: 1.0,
                    },
                };
            }
            // Upcast once at the algorithm boundary — the solver runs in f64.
            let algorithm_context_f64 = algorithm_context.to_f64();
            let algo_result = match response_order {
                StochasticOrder::StochasticDominance => match decreasing {
                    false => {
                        uncensored::<Increasing, false>(&algorithm_context_f64, config, progress)
                    }
                    true => {
                        uncensored::<Decreasing, false>(&algorithm_context_f64, config, progress)
                    }
                },
                StochasticOrder::HazardRateOrder => match decreasing {
                    false => {
                        uncensored::<Increasing, true>(&algorithm_context_f64, config, progress)
                    }
                    true => {
                        uncensored::<Decreasing, true>(&algorithm_context_f64, config, progress)
                    }
                },
            };
            let covariates = mem::take(&mut algorithm_context.x);
            let global_cdf = marginal_cdf(&algorithm_context.y, &algorithm_context.weight);
            let output = Self {
                increasing: !decreasing,
                cdfs: algo_result.cdfs,
                global_cdf,

                covariate_groups: covariate_order,
                covariates,
                ordering_info: algo_result.ordering_info,

                thresholds: algorithm_context.thresholds,
                quality_indicators: algo_result.quality_indicators,
            };
            debug_assert!({
                output.assert_consistent();
                true
            });
            output
        };

        match y_observed {
            None => Ok(uncensored_case(covariate_order)),
            Some(indicators) if !has_censoring(indicators, sample_weight) => {
                Ok(uncensored_case(covariate_order))
            }
            Some(indicators) => match response_order {
                StochasticOrder::StochasticDominance => {
                    let algorithm_context =
                        preprocess_censored(x, y, indicators, weight_to_use, &covariate_order);
                    // No thresholds means zero (positive-weight) events — every
                    // observation is censored or was dropped as zero-weight — so the
                    // Kaplan-Meier sub-CDF has no jump points anywhere: the empty fit
                    // (sub-CDF ≡ 0).
                    if algorithm_context.thresholds.is_empty() {
                        let empty = Fit {
                            increasing: !decreasing,
                            cdfs: Vec::with_capacity(0),
                            global_cdf: Vec::with_capacity(0),

                            covariate_groups: covariate_order,
                            covariates: Vec::with_capacity(0),
                            ordering_info: OrderingInfo::empty(),

                            thresholds: Vec::with_capacity(0),
                            quality_indicators: QualityIndicators {
                                precision: 0.0,
                                convergence_fraction: 1.0,
                            },
                        };
                        Ok(empty)
                    } else if algorithm_context.n_covariate() > MAX_LOWER_SET_NODES {
                        Err(Error::NotImplemented(
                            "censoring is supported for at most 8192 distinct partially ordered covariates",
                        ))
                    } else {
                        // The censored solver needs no quadratic program (Kaplan-Meier
                        // with clipping) — it runs
                        // directly in the caller's X/Y precision, no f64 widening needed.
                        let mut result = match decreasing {
                            false => censored::<Increasing, _, _>(&algorithm_context, progress),
                            true => censored::<Decreasing, _, _>(&algorithm_context, progress),
                        };
                        transpose(
                            &mut result.cdfs,
                            algorithm_context.n_threshold(),
                            algorithm_context.n_covariate(),
                        );
                        let global_cdf = marginal_kaplan_meier(
                            &algorithm_context.y,
                            &algorithm_context.y_observed,
                            &algorithm_context.weight,
                        );

                        let output = Fit {
                            increasing: !decreasing,
                            cdfs: result.cdfs,
                            global_cdf,

                            covariate_groups: covariate_order,
                            covariates: algorithm_context.x_unique,
                            ordering_info: result.ordering_info,

                            thresholds: algorithm_context.thresholds,
                            quality_indicators: result.quality_indicators,
                        };
                        debug_assert!({
                            output.assert_consistent();
                            true
                        });
                        Ok(output)
                    }
                }
                StochasticOrder::HazardRateOrder => Err(censored_hazard_rate_order_error()),
            },
        }
    }

    fn interpolate_covariate<'a>(
        &'a self,
        covariate: Self::XInput<'_>,
    ) -> impl CovariateInterpolator + IntoCdfIterator + 'a {
        let target: Vec<_> = unify_group_orders(covariate, &self.covariate_groups).collect();
        Interpolation::new(
            &target,
            &self.covariates,
            &self.ordering_info,
            self.increasing,
            (&self.cdfs, &self.global_cdf),
            &mut PredictionWorkspace::new(),
        )
    }

    fn thresholds(&self) -> &[Y] {
        &self.thresholds
    }

    fn assert_consistent(&self) {
        assert!(!self.thresholds.is_empty());
        assert!(self.thresholds.windows(2).all(|w| w[0] < w[1]));
        let n_threshold = self.thresholds.len();
        let n_covariate = self.cdfs.len() / n_threshold;

        assert_eq!(self.cdfs.len(), n_covariate * n_threshold);
        assert!(self.cdfs.iter().all(|v| (0.0..=1.0).contains(v)));
        assert!(
            self.cdfs
                .chunks_exact(self.thresholds.len())
                .all(|cdf| cdf.is_sorted())
        );

        assert!(self.covariate_groups.is_consistent());
        let covariate_dimension = self.covariate_groups.dimension;
        assert_eq!(self.covariates.len(), n_covariate * covariate_dimension);

        self.ordering_info.assert_consistent();
    }
}

impl<X: Float, Y: Float> Fit<X, Y> {
    pub fn interpolate_covariate_with_workspace(
        &self,
        covariate: <Self as IsotonicDistributionalRegressionFit>::XInput<'_>,
        workspace: &mut PredictionWorkspace,
    ) -> Interpolation<'_> {
        let target: Vec<_> = unify_group_orders(covariate, &self.covariate_groups).collect();
        Interpolation::new(
            &target,
            &self.covariates,
            &self.ordering_info,
            self.increasing,
            (&self.cdfs, &self.global_cdf),
            workspace,
        )
    }
}

/// Whether a fit has to account for censoring. Zero-weight observations are dropped during
/// preprocessing, and their censoring flag with them.
pub(crate) fn has_censoring<W: Float>(y_observed: &[bool], sample_weight: Option<&[W]>) -> bool {
    match sample_weight {
        None => y_observed.iter().any(|&observed| !observed),
        Some(weight) => y_observed
            .iter()
            .zip(weight)
            .any(|(&observed, &w)| !observed && w > W::zero()),
    }
}

pub(crate) fn censored_hazard_rate_order_error() -> Error {
    Error::NotImplemented(
        "censoring is not supported with partially ordered covariates under the hazard order constraint",
    )
}

/// Describes which groups of columns (i.e., dimensions of our covariate) are interchangeable and
/// how they should be compared.
///
/// For each group, the order to be used and the included columns.
#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct CovariateGroups {
    /// Dimensions can be grouped and an order applied to them together.
    pub groups: Vec<(PartialOrder, Vec<usize>)>,
    /// Dimensions that are not grouped
    pub ungrouped: Vec<usize>,
    /// Dimensionality of the covariate (size of all groups plus the number of ungrouped).
    pub dimension: usize,
}
impl CovariateGroups {
    #[must_use]
    pub fn empty(dimension: usize) -> Self {
        Self {
            groups: vec![],
            ungrouped: (0..dimension).collect(),
            dimension,
        }
    }
    pub fn parse(
        input: impl IntoIterator<Item = (impl AsRef<str>, impl IntoIterator<Item = usize>)>,
        covariate_dimension: usize,
    ) -> Result<Self, String> {
        let mut seen = vec![false; covariate_dimension];

        let mut groups = Vec::new();
        let mut ungrouped = Vec::new();
        for (name, members) in input {
            let partial_order = name.as_ref().parse()?;
            let mut new_members = Vec::new();
            for member in members {
                if member >= covariate_dimension {
                    return Err(format!(
                        "column index {member} above covariate dimension {covariate_dimension}"
                    ));
                }
                if seen[member] {
                    return Err(format!("column index {member} occurs at least twice"));
                }
                seen[member] = true;
                new_members.push(member);
            }
            if new_members.len() > 1 {
                groups.push((partial_order, new_members));
            } else {
                ungrouped.extend(new_members);
            }
        }

        ungrouped.extend(
            seen.into_iter()
                .enumerate()
                .filter(|(_, seen)| !seen)
                .map(|(i, _)| i),
        );

        Ok(Self {
            groups,
            ungrouped,
            dimension: covariate_dimension,
        })
    }
    #[must_use]
    pub fn is_consistent(&self) -> bool {
        let n_columns =
            self.ungrouped.len() + self.groups.iter().map(|(_, cs)| cs.len()).sum::<usize>();
        // The groups and ungrouped lists together must cover exactly the declared
        // dimension — downstream indexing uses `dimension` while the unified row
        // produced from the lists has `n_columns` entries.
        if n_columns != self.dimension {
            return false;
        }
        let mut seen = vec![false; n_columns];
        for &member in &self.ungrouped {
            if member >= n_columns || seen[member] {
                return false;
            }
            seen[member] = true;
        }
        for (_, members) in &self.groups {
            for &member in members {
                if member >= n_columns || seen[member] {
                    return false;
                }
                seen[member] = true;
            }
        }

        // is implied by pigeon-hole principle
        if !seen.into_iter().all(|b| b) {
            return false;
        }

        if self.dimension == 0 {
            return false;
        }

        true
    }
}

/// A family of partial orders for comparing vectors.
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PartialOrder {
    /// Product order on vectors: \(x \preceq y \iff \forall i,\; x_i \le y_i\).
    ComponentWise,
    /// First-order stochastic dominance (FSD):
    /// \(F_X(t) \ge F_Y(t)\ \forall t\), or equivalently
    /// \( \mathbb{E}[\varphi(X)] \le \mathbb{E}[\varphi(Y)] \) for all increasing \( \varphi \).
    StochasticDominance,
    /// Increasing convex order (ICX):
    /// \( \mathbb{E}[\varphi(X)] \le \mathbb{E}[\varphi(Y)] \) for all increasing convex \( \varphi \);
    /// equivalently \( \mathbb{E}[(X - t)_+] \le \mathbb{E}[(Y - t)_+] \ \forall t \).
    IncreasingConvexOrder,
}
impl Display for PartialOrder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let str = match self {
            PartialOrder::ComponentWise => "comp",
            PartialOrder::StochasticDominance => "sd",
            PartialOrder::IncreasingConvexOrder => "icx",
        };
        f.write_str(str)
    }
}
impl FromStr for PartialOrder {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_lowercase().as_str() {
            "comp" => Ok(Self::ComponentWise),
            "sd" => Ok(Self::StochasticDominance),
            "icx" => Ok(Self::IncreasingConvexOrder),
            unknown => Err(format!(
                "unknown PartialOrder identifier \"{unknown}\", I know \"comp\", \"sd\" and \"icx\"",
            )),
        }
    }
}

/// Pre-processing results that the algorithm needs for the uncensored partial-order solver.
///
/// Weights are stored as `f64` because the partial-order solver runs in `f64` end-to-end
/// in `f64`. Preprocessing converts the caller's `W: Float` weights into `f64`
/// here so the algorithm doesn't have to.
pub struct UncensoredContext<X, Y> {
    /// Unique covariates in a flattened covariate-major matrix
    pub x: Vec<X>,
    /// Total weight of all observations at the covariate, same length as `covariates` field
    pub x_weight: Vec<f64>,

    /// Responses sorted increasing, not deduplicated
    pub y: Vec<Y>,
    /// Weights in the same order as the responses
    pub weight: Vec<f64>,
    /// Covariate index of this observation
    pub x_indices: Vec<usize>,

    /// Unique response values (must have an uncensored observation)
    pub thresholds: Vec<Y>,
}

impl<X, Y> UncensoredContext<X, Y> {
    #[must_use]
    pub fn n(&self) -> usize {
        self.y.len()
    }
    #[must_use]
    pub fn n_covariate(&self) -> usize {
        self.x_weight.len()
    }
    #[must_use]
    pub fn n_threshold(&self) -> usize {
        self.thresholds.len()
    }
    #[must_use]
    pub fn dimension(&self) -> usize {
        debug_assert_eq!(self.x.len() % self.n_covariate(), 0);

        self.x.len() / self.n_covariate()
    }
}

impl<X: Float, Y: Float> UncensoredContext<X, Y> {
    /// Convert to an f64/f64 context. Used at the partial-order algorithm boundary, which
    /// solves in f64 regardless of the user's `X`/`Y`.
    /// Weights are already `f64` (see field docs), so this only widens covariates and responses.
    #[must_use]
    pub fn to_f64(&self) -> UncensoredContext<f64, f64> {
        UncensoredContext {
            x: self.x.iter().map(|v| v.to_f64().unwrap()).collect(),
            x_weight: self.x_weight.clone(),
            y: self.y.iter().map(|v| v.to_f64().unwrap()).collect(),
            weight: self.weight.clone(),
            x_indices: self.x_indices.clone(),
            thresholds: self
                .thresholds
                .iter()
                .map(|v| v.to_f64().unwrap())
                .collect(),
        }
    }
}

impl<X: PartialOrd, Y: PartialOrd> UncensoredContext<X, Y> {
    pub fn validate(&self) {
        if self.n_covariate() == 0 {
            // Every observation had zero weight
            assert!(self.x.is_empty());
        } else {
            let covariate_dimension = self.dimension();
            assert_eq!(self.x.len(), self.n_covariate() * covariate_dimension);
            assert!(self.x.chunks_exact(covariate_dimension).is_sorted());
        }

        assert_eq!(self.y.len(), self.n());
        assert_eq!(self.weight.len(), self.n());
        assert_eq!(self.x_indices.len(), self.n());

        assert!(self.y.is_sorted());

        let mut seen = vec![false; self.n_covariate()];
        for &index in &self.x_indices {
            assert!(index < self.n_covariate());
            seen[index] = true;
        }
        assert!(seen.into_iter().all(|b| b));
    }
}

/// Pre-processing results for the censored partial-order solver.
///
/// The censored solver needs no quadratic program (Kaplan-Meier with clipping), so `X` and `Y` flow through
/// at the caller's precision. Weights are still stored as `f64` because `KaplanMeier` and the
/// pooling accumulators run in `f64`; preprocessing converts the caller's `W: Float` weights
/// into `f64` here.
pub struct CensoredContext<X, Y> {
    // Covariate index of this observation
    pub x: Vec<usize>,
    // Responses sorted increasing, deduplicated
    pub y: Vec<usize>,
    // Censoring indicators in the same order as the responses, true is observed, false is
    // right-censored.
    pub y_observed: Vec<bool>,
    // Weights in the same order as the responses
    pub weight: Vec<f64>,

    // Unique covariates in a flattened covariate-major matrix
    pub x_unique: Vec<X>,
    // Total weight of all observations at the covariate, one for each unique covariate
    pub x_weight: Vec<f64>,

    /// Only thresholds that have at least one uncensored observation
    pub thresholds: Vec<Y>,
}

impl<X, Y> CensoredContext<X, Y> {
    #[must_use]
    pub fn n(&self) -> usize {
        self.y.len()
    }
    #[must_use]
    pub fn n_covariate(&self) -> usize {
        self.x_weight.len()
    }
    #[must_use]
    pub fn n_threshold(&self) -> usize {
        self.thresholds.len()
    }
    #[must_use]
    pub fn covariate_dimension(&self) -> usize {
        debug_assert_eq!(self.x_unique.len() % self.x_weight.len(), 0);

        self.x_unique.len() / self.x_weight.len()
    }
}

impl<X, Y> CensoredContext<X, Y> {
    pub fn validate(&self) {
        assert_eq!(self.y.len(), self.n());
        assert_eq!(self.weight.len(), self.n());
        assert_eq!(self.x.len(), self.n());

        assert!(self.y.is_sorted());

        let mut seen = vec![false; self.n_covariate()];
        for &index in &self.x {
            assert!(index < self.n_covariate());
            seen[index] = true;
        }
        assert!(seen.into_iter().all(|b| b));
    }
}

pub struct AlgorithmOutput {
    /// Algorithm output CDF values, in f32. The solver and downstream PAVA run in f64;
    /// each algorithm narrows once at its return boundary to match `Fit::cdfs`.
    pub cdfs: Vec<f32>,
    pub ordering_info: OrderingInfo,
    pub quality_indicators: QualityIndicators,
}

pub type NodeID = usize;

#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Debug, Eq, PartialEq)]
pub struct OrderingInfo {
    /// Size of the graph (the number of covariates)
    pub n: usize,
    /// For each node, its children in the Hasse diagram
    pub smaller: Csr,
    /// For each node, its parents in the Hasse diagram
    pub larger: Csr,

    /// Minimal elements
    pub min: Vec<NodeID>,
    /// Maximal elements
    pub max: Vec<NodeID>,
}

impl OrderingInfo {
    #[must_use]
    pub fn empty() -> Self {
        Self {
            n: 0,
            smaller: Csr {
                offsets: vec![],
                nodes: vec![],
            },
            larger: Csr {
                offsets: vec![],
                nodes: vec![],
            },
            min: vec![],
            max: vec![],
        }
    }
    #[must_use]
    pub fn from_edges(mut edges: Vec<(NodeID, NodeID)>, n: usize) -> Self {
        edges.sort_unstable_by_key(|&(small, _)| small);
        debug_assert!(edges.windows(2).all(|w| w[0] != w[1]));
        let larger = Csr::from_sorted(&edges, |(small, large)| (small, large), n);
        edges.sort_unstable_by_key(|&(_, large)| large);
        let smaller = Csr::from_sorted(&edges, |(small, large)| (large, small), n);

        let min = (0..n).filter(|&i| smaller.get(i).is_empty()).collect();
        let max = (0..n).filter(|&i| larger.get(i).is_empty()).collect();

        Self {
            n,
            smaller,
            larger,
            min,
            max,
        }
    }
    pub fn assert_consistent(&self) {
        assert!(self.min.iter().all(|&i| i < self.n));
        assert!(self.max.iter().all(|&i| i < self.n));

        assert_eq!(
            self.min.iter().collect::<HashSet<_>>().len(),
            self.min.len(),
        );
        assert_eq!(
            self.max.iter().collect::<HashSet<_>>().len(),
            self.max.len(),
        );
    }
}

#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[derive(Debug, Eq, PartialEq)]
pub struct Csr {
    // Nodes for node `i` are in `offsets[i]..offsets[i + 1]` (could be an empty range)
    offsets: Vec<usize>,
    // IDs of other nodes
    nodes: Vec<NodeID>,
}

impl Csr {
    pub fn from_sorted<F: Fn((NodeID, NodeID)) -> (NodeID, NodeID)>(
        edges: &[(NodeID, NodeID)],
        indexer: F,
        n: usize,
    ) -> Self {
        debug_assert!(edges.iter().map(|&pair| indexer(pair).0).is_sorted());

        let mut offsets = Vec::with_capacity(n);
        let mut nodes = Vec::with_capacity(edges.len());

        let mut edges_index = 0;
        for small in 0..n {
            offsets.push(nodes.len());
            while edges_index < edges.len() && indexer(edges[edges_index]).0 == small {
                nodes.push(indexer(edges[edges_index]).1);
                edges_index += 1;
            }
        }

        Csr { offsets, nodes }
    }
    #[must_use]
    pub fn get(&self, index: usize) -> &[NodeID] {
        debug_assert!(index < self.offsets.len());

        if index < self.offsets.len() - 1 {
            &self.nodes[self.offsets[index]..self.offsets[index + 1]]
        } else {
            debug_assert_eq!(index, self.offsets.len() - 1);
            &self.nodes[self.offsets[self.offsets.len() - 1]..self.nodes.len()]
        }
    }
}

#[derive(Copy, Clone)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct QualityIndicators {
    /// Largest monotonicity violation -- in the threshold or the covariate direction --
    /// that the output composition absorbed while making the emitted CDFs exactly
    /// monotone in both. Solver round-off, so typically at the solve tolerance or below.
    pub precision: f64,
    /// Fraction of threshold solves that converged within the iteration budget. Fits that need no
    /// iterations, such as those on censored responses, have nothing to converge and report 1.
    pub convergence_fraction: f64,
}

#[cfg(test)]
mod test {
    use super::Fit;
    use crate::error::Error;
    use crate::partial_order::{Config, CovariateGroups, MAX_LOWER_SET_NODES, SolverSettings};
    use crate::structures::StochasticOrder;
    use crate::{IsotonicDistributionalRegressionFit, NoProgress};

    fn tight_config() -> Config {
        Config {
            solver_settings: SolverSettings::default()
                .verbose(false)
                .eps_abs(1e-8)
                .eps_rel(1e-8)
                .max_iter(20_000),
        }
    }

    fn fit(covariates: &[f64], responses: &[f64], observed: Option<&[bool]>) -> Fit<f64, f64> {
        Fit::fit::<f64>(
            covariates,
            responses,
            observed,
            None,
            CovariateGroups::empty(2),
            StochasticOrder::StochasticDominance,
            false,
            tight_config(),
            &NoProgress,
        )
        .unwrap()
    }

    const COVARIATES: [f64; 8] = [
        0.0, 0.0, //
        0.0, 1.0, //
        1.0, 0.0, //
        1.0, 1.0, //
    ];
    const RESPONSES: [f64; 4] = [1.0, 2.0, 2.0, 3.0];

    /// `y_observed = Some(all true)` and `y_observed = None` describe the same data
    /// and dispatch to the same uncensored solver.
    #[test]
    fn test_all_observed_flags_match_unflagged_fit() {
        let unflagged = fit(&COVARIATES, &RESPONSES, None);
        let flagged = fit(&COVARIATES, &RESPONSES, Some(&[true; 4]));

        assert_eq!(flagged.thresholds(), unflagged.thresholds());
        assert_eq!(flagged.cdfs.len(), unflagged.cdfs.len());
        for (a, b) in flagged.cdfs.iter().zip(unflagged.cdfs.iter()) {
            assert!((a - b).abs() < 1e-4, "{a} vs {b}");
        }
    }

    /// All-censored input has zero events, hence no thresholds: the empty fit — the
    /// sub-CDF that stays at 0, which is what predictions report.
    #[test]
    fn test_all_censored_yields_empty_fit() {
        let fit = fit(&COVARIATES, &RESPONSES, Some(&[false; 4]));
        assert!(fit.thresholds().is_empty());
        assert!(fit.cdfs.is_empty());
        assert_eq!(fit.cdf_at(&COVARIATES[..2], 1.5), 0.0);
    }

    /// The censored solver is direct and an empty fit solves nothing, so nothing can fail to
    /// converge.
    #[test]
    fn test_fits_without_iterations_report_full_convergence() {
        let censored = fit(&COVARIATES, &RESPONSES, Some(&[true, true, false, true]));
        assert_eq!(censored.quality_indicators.convergence_fraction, 1.0);

        let all_censored = fit(&COVARIATES, &RESPONSES, Some(&[false; 4]));
        assert_eq!(all_censored.quality_indicators.convergence_fraction, 1.0);

        let zero_weights = Fit::<f64, f64>::fit(
            &COVARIATES,
            &RESPONSES,
            None,
            Some(&[0.0; 4]),
            CovariateGroups::empty(2),
            StochasticOrder::StochasticDominance,
            false,
            Config::default(),
            &NoProgress,
        )
        .unwrap();
        assert!(zero_weights.thresholds().is_empty());
        assert_eq!(zero_weights.quality_indicators.convergence_fraction, 1.0);
    }

    /// The groups and ungrouped lists must cover exactly `dimension` columns, and no
    /// member index may reach beyond it — `fit` rejects such orders with `Err` via
    /// this check.
    #[test]
    fn test_covariate_groups_consistency_requires_matching_dimension() {
        let cg = |ungrouped: Vec<usize>, dimension| CovariateGroups {
            groups: vec![],
            ungrouped,
            dimension,
        };
        assert!(cg(vec![0, 1], 2).is_consistent());
        // Declared dimension exceeds the covered columns.
        assert!(!cg(vec![0], 2).is_consistent());
        // Member index beyond the declared dimension.
        assert!(!cg(vec![0, 1], 1).is_consistent());
    }

    /// The censored solver's capacity limit counts unique covariate rows (what its
    /// bitsets index), not observation records: two covariates spread over more than
    /// 8192 records must fit fine. Two events define the threshold grid; the record
    /// count comes from censored mass at distinct responses above them.
    #[test]
    fn test_censored_capacity_counts_covariates_not_observations() {
        let n_censored = 8193usize;
        let mut covariates = Vec::new();
        let mut responses = Vec::new();
        let mut observed = Vec::new();
        for c in 0..2 {
            covariates.extend([c as f64, c as f64]);
            responses.push(c as f64 * 0.5);
            observed.push(true);
        }
        for i in 0..n_censored {
            let c = i % 2;
            covariates.extend([c as f64, c as f64]);
            responses.push(1.0 + i as f64);
            observed.push(false);
        }

        let fit = Fit::<f64, f64>::fit::<f64>(
            &covariates,
            &responses,
            Some(&observed),
            None,
            CovariateGroups::empty(2),
            StochasticOrder::StochasticDominance,
            false,
            Config::default(),
            &NoProgress,
        )
        .unwrap();
        assert_eq!(fit.thresholds().len(), 2);
    }

    /// More distinct covariates than the bitsets can index are an error, not a panic.
    #[test]
    fn test_censored_above_capacity_is_an_error() {
        let n = MAX_LOWER_SET_NODES + 1;
        let covariates: Vec<_> = (0..n).flat_map(|i| [i as f64, i as f64]).collect();
        let responses: Vec<_> = (0..n).map(|i| (i % 2) as f64).collect();
        let observed: Vec<_> = (0..n).map(|i| i % 3 > 0 || i % 2 == 0).collect();
        let result = Fit::<f64, f64>::fit::<f64>(
            &covariates,
            &responses,
            Some(&observed),
            None,
            CovariateGroups::empty(2),
            StochasticOrder::StochasticDominance,
            false,
            Config::default(),
            &NoProgress,
        );
        assert!(matches!(result, Err(Error::NotImplemented(_))));
    }

    /// A common factor in the weights doesn't change the estimator, so it may not change the
    /// marginal CDF either, also when the weights leave the range of f32.
    #[test]
    fn test_marginal_cdf_with_weights_outside_f32_range() {
        let covariates = [0.0, 1.0, 1.0, 0.0, 0.5, 0.5];
        let responses = [1.0, 2.0, 3.0];
        let incomparable = [5.0, -5.0];
        for (observed, expected) in [
            (None, [1.0 / 3.0, 2.0 / 3.0, 1.0].as_slice()),
            (Some([true, false, true]), &[1.0 / 3.0, 1.0]),
            (Some([true, true, false]), &[1.0 / 3.0, 2.0 / 3.0]),
        ] {
            for weight in [1.0, 1e-50, 1e39] {
                let fit = Fit::<f64, f64>::fit(
                    &covariates,
                    &responses,
                    observed.as_ref().map(|observed| observed.as_slice()),
                    Some(&[weight; 3]),
                    CovariateGroups::empty(2),
                    StochasticOrder::StochasticDominance,
                    false,
                    Config::default(),
                    &NoProgress,
                )
                .unwrap();
                let cdf: Vec<_> = fit.cdf(&incomparable).collect();
                assert_eq!(cdf.len(), expected.len());
                for (got, want) in cdf.iter().zip(expected) {
                    assert!((got - want).abs() < 1e-6, "weight {weight:e}: {cdf:?}");
                }
                assert_eq!(fit.quantile(&incomparable, 0.2, false), 1.0);
            }
        }
    }

    /// `global_cdf` is the pooled Kaplan-Meier with one value per threshold —
    /// duplicate responses across covariates fold into the same jump.
    /// Pooled: t=1: n=5, d=2 → F=0.4; t=2: n=3, d=2 → F=0.8.
    /// Per covariate (already isotone): A = [1/2, 1], B = [1/3, 2/3].
    #[test]
    fn test_censored_global_cdf_is_pooled_kaplan_meier() {
        let covariates = [
            0.0, 0.0, // A
            0.0, 0.0, // A
            1.0, 1.0, // B
            1.0, 1.0, // B
            1.0, 1.0, // B
        ];
        let responses = [1.0, 2.0, 1.0, 2.0, 2.0];
        let observed = [true, true, true, true, false];
        let fit = fit(&covariates, &responses, Some(&observed));

        assert_eq!(fit.thresholds(), &[1.0, 2.0]);
        let expected_cdfs = [0.5, 1.0, 1.0 / 3.0, 2.0 / 3.0];
        assert_eq!(fit.cdfs.len(), expected_cdfs.len());
        for (got, want) in fit.cdfs.iter().zip(expected_cdfs.iter()) {
            assert!((got - want).abs() < 1e-5, "{:?}", fit.cdfs);
        }

        assert_eq!(fit.global_cdf.len(), fit.thresholds().len());
        for (got, want) in fit.global_cdf.iter().zip([0.4, 0.8].iter()) {
            assert!((got - want).abs() < 1e-6, "{:?}", fit.global_cdf);
        }
    }
}
