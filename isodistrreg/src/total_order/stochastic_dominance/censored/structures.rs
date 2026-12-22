use crate::structures::{MAX_OBSERVATIONS, Observation};
use crate::total_order;
use crate::total_order::stochastic_dominance::censored::propagate_bounds::COLLAPSE_CHECK_MIN_LEN;
use crate::total_order::structures::CovariateStatistic;

pub type Partition = total_order::structures::Partition<(), ()>;

/// Flag bit marking an observed (uncensored) item in `Estimates::walk_x`.
pub const WALK_OBSERVED_BIT: u32 = 1 << 31;

impl Partition {
    pub fn new(index: usize) -> Self {
        Self {
            index,
            weight: (),
            value: (),
        }
    }
}

/// Combinatorial oracle for "is the interval Kaplan-Meier survival over the covariate
/// interval `[r, s]` exactly 0 once observations `..=data_index` are consumed?", in O(1)
/// per query.
///
/// Derivation: an interval Kaplan-Meier survival is exactly 0 iff the interval's last
/// positive-weight observation (response order, events before censorings at ties) is an
/// EVENT — only then is some factor exactly `1 - w/w`. Clipping preserves this: for any
/// split, the side containing that observation is itself exactly 0 by induction over the
/// span, so the clip interval's lower edge is 0. The condition is purely combinatorial —
/// immune to f32 drift — and monotone in `data_index`: once the interval's last
/// observation is consumed, it holds forever. CDF values that are mathematically exactly
/// 1.0 must come out as exactly 1.0 (downstream consumers like `prediction::mean`'s
/// proper-CDF gate test `== 1.0`), which the estimator cells achieve by consulting this
/// oracle on every write.
///
/// Representation: per covariate `x`, `m[x] = (t[x] << 1) | e[x]`, where `t[x]` is the
/// index into the response-sorted observations of x's last observation and `e[x]` is
/// whether that observation is an event. The `t` values are distinct across covariates
/// (each observation index belongs to exactly one covariate), so a range-max over `m`
/// is achieved by the max-`t` covariate and a single value yields both "which
/// observation is the interval's last" and "is it an event". A covariate that keeps no
/// observations (all censored below every event) retains the initial `m[x] = 0`, which
/// reads as "censored observation at index 0" — even, so it never completes anything,
/// which is exactly right for an empty covariate; the collision with a real censored
/// index-0 observation is harmless for the same reason (and unreachable besides:
/// preprocessing makes the first observation an event).
///
/// Every hot query site grows its interval one covariate at a time (nested-extension
/// order), so the range-max needs no index structure: callers fold [`Self::marker`] into
/// a running max and test it with [`Self::completes_marker`] — O(1) per query, and the
/// oracle stores nothing beyond `m` itself. The linear-scan
/// [`Self::completes_with_all_data`] and [`Self::range_max`] serve the once-per-call
/// finalization path and debug asserts.
#[derive(Debug)]
pub struct CompletionIndex {
    /// `m[x] = (t[x] << 1) | e[x]` as documented on the struct; `m[x] == 0` (no
    /// observation, or a censored observation at index 0) is even and so correctly
    /// never completes.
    m: Vec<u32>,
}

impl CompletionIndex {
    pub fn new(observations: &[Observation<usize, usize, bool, f32>], n_covariate: usize) -> Self {
        // `t` is stored in the upper 31 bits of a u32, which `MAX_OBSERVATIONS` guarantees
        // suffices (the largest index is `len - 1`).
        debug_assert!(observations.len() <= MAX_OBSERVATIONS);

        // Last observation per covariate: index and event bit.
        let mut m = vec![0u32; n_covariate];
        for (index, observation) in observations.iter().enumerate() {
            debug_assert!(observation.weight > 0.0);
            m[observation.x] = ((index as u32) << 1) | u32::from(observation.observed);
        }
        Self { m }
    }

    /// The marker `m[x]` of covariate `x`, for the hot callers' running range-max.
    #[inline(always)]
    pub fn marker(&self, x: usize) -> u32 {
        self.m[x]
    }

    /// Is the interval Kaplan-Meier survival exactly 0 once observations `..=data_index`
    /// are consumed, for an interval whose marker range-max is `marker_max`? True iff
    /// the interval's last observation is an event that has already been consumed.
    /// (`marker_max == 0` ⇒ no observation ⇒ false via the event-bit check.)
    #[inline(always)]
    pub fn completes_marker(marker_max: u32, data_index: usize) -> bool {
        (marker_max & 1) == 1 && ((marker_max >> 1) as usize) <= data_index
    }

    /// Inclusive range-max of `m` over covariates `[r, s]` by linear scan — for the cold
    /// finalization path and debug asserts; hot callers maintain the max incrementally
    /// via [`Self::marker`].
    pub(crate) fn range_max(&self, r: usize, s: usize) -> u32 {
        debug_assert!(r <= s);
        self.m[r..=s].iter().copied().max().unwrap()
    }

    /// [`Self::completes_marker`] with every observation consumed: true iff the
    /// interval's last observation is an event. Linear scan — the only caller walks
    /// disjoint partition ranges once per algorithm call (O(C) total).
    pub fn completes_with_all_data(&self, r: usize, s: usize) -> bool {
        self.range_max(r, s) & 1 == 1
    }
}

/// The Kaplan-Meier running state of one (r, s) cell — only touched when `update_value`
/// actually folds observations. Kept in its own array (12 bytes) so the hot bound-propagation
/// reader streams only the contiguous `values`/`values_row` it needs.
#[derive(Clone, Debug)]
pub struct SurvivalComputationCold {
    /// The Kaplan-Meier estimator (based on `count` samples). Updated incrementally inside
    /// `update_value`; clipped to the bounds and the result stored as the corresponding entry in
    /// `Estimates::values`.
    pub raw_value: f32,
    /// Sum of weight of included observations.
    pub weight: f32,
    /// Number of samples included in the computation of the raw value. `u32` suffices by
    /// the crate-wide [`MAX_OBSERVATIONS`] bound.
    pub count: u32,
}

/// Lower/upper clip bound of one (r, s) cell — `(NaN, NaN)` for diagonal singletons.
/// Produced by `propagate_bounds_with_row` and consumed by `update_value` in the same step;
/// flows through registers, never stored in a per-cell array.
pub type Bounds = (f32, f32);

/// Stores partial survival / Kaplan-Meier estimator computations for all sub intervals.
///
/// Hot/cold split: the clipped `value` of every (r, s) lives in `values` so that the hottest
/// reader (`Estimates::propagate_bounds`) walks a contiguous `[f32]` slice; the rest of the
/// per-interval state lives in `cold` at the same index.
#[derive(Debug)]
pub struct Estimates {
    len: usize,
    /// Clipped K-M value of each (r, s). Same triangular layout as `cold`. Indexed via
    /// `compute_index((r, s), len)` so `(r, i)` for `i` increasing is sequential within column `i`,
    /// and `(i+1, s)` for `i` increasing is sequential within column `s`.
    pub values: Vec<f32>,
    /// Row-major mirror of `values`: `(r, s)` at `compute_row_index((r, s), len)`, so `(r, k)`
    /// for `k` increasing is sequential. The bound-propagation kernel reads a row operand and
    /// a column operand per cell; without the mirror the row side needs a strided gather
    /// (one cache line per element), which measured at ~26% of kernel-bound fits. Every
    /// value write maintains both copies (the second store is sequential and cheap).
    pub values_row: Vec<f32>,
    /// K-M running state of each (r, s). Indexed identically to `values`.
    pub cold: Vec<SurvivalComputationCold>,
    /// Minimum reduction length at which the checkpointed kernel mode runs — one
    /// comparison decides the kernel dispatch. `COLLAPSE_CHECK_MIN_LEN` when the fit's
    /// censored share is at least 8%, `usize::MAX` (checkpoints never) below that: the
    /// clip is provably vacuous on uncensored data, so at low censored shares the bounds
    /// almost never collapse and checkpoint reduces on the long cells are pure overhead
    /// with no exits to pay for them (measured: 5% censoring nets a ~1% loss, 10% a
    /// small win). A pure function of the input data, so results stay deterministic and
    /// host-independent.
    pub checkpoint_min_len: usize,
    /// Exact-0 completion oracle. Consulted on every cell write so that intervals whose
    /// survival is mathematically exactly 0 are pinned to exactly 0 the moment they
    /// complete, immune to the f32 drift of the running Kaplan-Meier bookkeeping.
    pub completion: CompletionIndex,
    /// Covariate index of each observation (response order, parallel to the context's
    /// `observations`), with [`WALK_OBSERVED_BIT`] set on uncensored items. The hot K-M
    /// walk in `update_value` filters on this pure 4-byte stream instead of dragging
    /// 24-byte `Observation`s through cache; the weight in `walk_w` is only read for
    /// items that pass the filter.
    pub walk_x: Vec<u32>,
    /// Weight of each observation, parallel to `walk_x`.
    pub walk_w: Vec<f32>,
    /// Cumulative covariate weights, shifted by one: `cum_w[x + 1]` is the cumulative
    /// weight through covariate `x` and `cum_w[0] == 0.0`, so a cell's total weight is
    /// the branch-free difference `cum_w[s + 1] - cum_w[r]`. Bitwise equal to the
    /// branching form: subtracting the leading exact 0.0 is an IEEE no-op. A flat `f32`
    /// copy (16 values per cache line) instead of the strided `CovariateStatistic` field
    /// loads `update_value` would otherwise issue twice per cell.
    pub cum_w: Vec<f32>,
}

impl Estimates {
    pub fn new(
        n: usize,
        start_count: usize,
        completion: CompletionIndex,
        observations: &[Observation<usize, usize, bool, f32>],
        covariate_statistics: &[CovariateStatistic],
    ) -> Self {
        let total = n * (n + 1) / 2;
        let values = vec![1.0; total];
        let values_row = vec![1.0; total];
        let cold = vec![
            SurvivalComputationCold {
                raw_value: 1.0,
                weight: 0.0,
                count: start_count as u32,
            };
            total
        ];
        let censored_count = observations.iter().filter(|o| !o.observed).count();
        let checkpoint_min_len = if censored_count * 100 >= observations.len() * 8 {
            COLLAPSE_CHECK_MIN_LEN
        } else {
            usize::MAX
        };
        // Covariate indices share their u32 with the flag in the top bit; `MAX_OBSERVATIONS`
        // keeps them below it (the largest covariate index is at most `observations.len() - 1`).
        debug_assert!(observations.len() <= MAX_OBSERVATIONS);
        let walk_x = observations
            .iter()
            .map(|o| o.x as u32 | if o.observed { WALK_OBSERVED_BIT } else { 0 })
            .collect();
        let walk_w = observations.iter().map(|o| o.weight).collect();
        debug_assert_eq!(covariate_statistics.len(), n);
        let cum_w = std::iter::once(0.0)
            .chain(covariate_statistics.iter().map(|c| c.cumulative_weight))
            .collect();
        Self {
            len: n,
            values,
            values_row,
            cold,
            checkpoint_min_len,
            completion,
            walk_x,
            walk_w,
            cum_w,
        }
    }
    /// Index into the array - `r` is inclusive, `s` is inclusive
    #[inline(always)]
    pub fn compute_index((r, s): (usize, usize), len: usize) -> usize {
        debug_assert!(r <= s);
        debug_assert!(s < len);

        s * (s + 1) / 2 + r
    }
    /// Index into the row-major mirror `values_row` — row `r` (length `len - r`) starts after
    /// rows `0..r`, whose lengths sum to `r * (2 * len + 1 - r) / 2` (the product is always
    /// even, and `r < len` keeps the inner term positive).
    #[inline(always)]
    pub fn compute_row_index((r, s): (usize, usize), len: usize) -> usize {
        debug_assert!(r <= s);
        debug_assert!(s < len);

        r * (2 * len + 1 - r) / 2 + (s - r)
    }
    pub fn len(&self) -> usize {
        self.len
    }

    /// Read the clipped value at (r, s).
    #[inline(always)]
    pub fn value(&self, r: usize, s: usize) -> f32 {
        self.values[Self::compute_index((r, s), self.len)]
    }
    /// Write the clipped value at `idx` = (r, s), maintaining the row-major mirror.
    ///
    /// `idx`/`row_idx` must be `compute_index((r, s))`/`compute_row_index((r, s))` for one
    /// cell with `r <= s < len` — every caller derives them exactly that way, which keeps
    /// both inside the triangle. The explicit bounds checks were two extra
    /// compare-and-branches on the hottest store in the crate (every cell visit ends
    /// here).
    #[inline(always)]
    pub fn set_value(&mut self, idx: usize, row_idx: usize, value: f32) {
        // The bound kernels reduce stored values with bare (NaN-propagating) hardware
        // min/max and the pool comparisons unwrap `partial_cmp`, so a single stored NaN
        // poisons every later reduction; infinities would survive the clips and corrupt
        // pooled comparisons the same way. (The diagonal `(NaN, NaN)` bounds sentinel
        // never reaches a store: `f32::max`/`f32::min` ignore NaN operands.)
        debug_assert!(value.is_finite(), "stored a non-finite estimator value");
        // `idx` and `row_idx` must address the SAME cell in the two mirrors — this is the
        // safety contract of the unchecked stores below and what keeps the mirrors
        // coherent. Recover (r, s) by inverting the triangle index and recompute the row
        // index from it.
        #[cfg(debug_assertions)]
        {
            let s = ((8 * idx + 1).isqrt() - 1) / 2;
            let r = idx - s * (s + 1) / 2;
            debug_assert!(r <= s && s < self.len, "idx is not a triangle index");
            debug_assert_eq!(
                row_idx,
                Self::compute_row_index((r, s), self.len),
                "idx and row_idx address different cells (({r}, {s}) vs row_idx {row_idx})",
            );
        }
        debug_assert!(idx < self.values.len());
        debug_assert!(row_idx < self.values_row.len());
        // SAFETY: see above — triangle indices of a valid (r, s) cell.
        unsafe {
            *self.values.get_unchecked_mut(idx) = value;
            *self.values_row.get_unchecked_mut(row_idx) = value;
        }
    }

    /// Debug-only: the column-major triangle and its row-major mirror must hold bitwise
    /// identical values at every cell. Every write maintains both copies through
    /// [`Self::set_value`]; a divergence means some cell was updated through one layout
    /// only, and the bound kernels — which read the row operand from one mirror and the
    /// column operand from the other — would silently reduce inconsistent state.
    #[cfg(debug_assertions)]
    pub(crate) fn assert_mirrors_coherent(&self) {
        for r in 0..self.len {
            for s in r..self.len {
                let idx = Self::compute_index((r, s), self.len);
                let row_idx = Self::compute_row_index((r, s), self.len);
                assert!(
                    self.values[idx].to_bits() == self.values_row[row_idx].to_bits(),
                    "value mirrors diverged at ({r}, {s}): {} vs {}",
                    self.values[idx],
                    self.values_row[row_idx],
                );
            }
        }
    }
}

impl Estimates {
    /// Bridge from the uncensored-prefix `accelerated_pava` into the generalized-PAVA hot loop.
    /// Both phases run in f32.
    pub fn from_partial_uncensored_solution(
        covariate_statistics: &[CovariateStatistic],
        start_count: usize,
        completion: CompletionIndex,
        observations: &[Observation<usize, usize, bool, f32>],
    ) -> Self {
        let len = covariate_statistics.len();
        // The completion queries below test against `start_count - 1`, and the pinning
        // argument requires the consumed prefix to be all-observed: `accelerated_pava`
        // stops at the first censored observation, so whenever an interval's last
        // observation lies inside the prefix, its event bit holds automatically.
        debug_assert!(start_count >= 1);
        debug_assert!(
            observations[..start_count].iter().all(|o| o.observed),
            "the uncensored-prefix bridge consumed a censored observation",
        );

        let mut estimates = Estimates::new(
            len,
            start_count,
            completion,
            observations,
            covariate_statistics,
        );

        // Summed per covariate, because the PAVA's Fenwick tree only yields it as a difference
        // of rounded partial sums: that is not exactly 0 for a covariate of which nothing has
        // been consumed, and a large share of its weight if the covariate is light.
        let mut consumed_weight = vec![0.0; len];
        for observation in &observations[..start_count] {
            consumed_weight[observation.x] += observation.weight;
        }

        let mut index = 0;
        for s in 0..len {
            let weight_consumed = consumed_weight[s];

            // Filling in the rest of the triangle. The loop runs r descending so the
            // completion queries can fold `marker(r)` into a running range-max over
            // `[r, s]`; the body is order-independent (iteration r only reads
            // `prev_values[r]`/`prev_cold[r]` and writes `curr_values[r]`/`curr_cold[r]`).
            let (prev_values, curr_values) = estimates.values[index - s..].split_at_mut(s);
            let (prev_cold, curr_cold) = estimates.cold[index - s..].split_at_mut(s);
            let mut marker_max = estimates.completion.marker(s);
            for r in (0..s).rev() {
                marker_max = marker_max.max(estimates.completion.marker(r));
                debug_assert_eq!(marker_max, estimates.completion.range_max(r, s));
                let prev_value = prev_values[r];
                let prev_cold = &prev_cold[r];
                let curr_value = &mut curr_values[r];
                let curr_cold = &mut curr_cold[r];

                curr_cold.weight = prev_cold.weight + weight_consumed;
                let previous_full_weight = if r > 0 {
                    covariate_statistics[s - 1].cumulative_weight
                        - covariate_statistics[r - 1].cumulative_weight
                } else {
                    covariate_statistics[s - 1].cumulative_weight
                };
                let current_full_weight = covariate_statistics[s].weight;
                let share = weight_consumed / current_full_weight;
                let total_full_weight = previous_full_weight + current_full_weight;
                if total_full_weight > 0.0 {
                    curr_cold.raw_value = (previous_full_weight * prev_value
                        + current_full_weight * (1.0 - share))
                        / total_full_weight;
                } else {
                    // This covariate corresponds only has censored observations that were
                    // discarded, because they occur below any other uncensored observation, we
                    // simply replicate the value on the left instead of computing as an average
                    curr_cold.raw_value = prev_value;
                }
                debug_assert!(curr_cold.raw_value.is_finite());
                // Bridge values come from f32 ratio/cumulative-weight arithmetic and a
                // bridged partition can survive untouched to the final row, so completed
                // intervals are pinned to exactly 0 here too. The uncensored prefix is
                // all-observed (`accelerated_pava` stops at the first censored
                // observation), so whenever the interval's last observation lies inside
                // the consumed prefix its event bit holds automatically.
                if CompletionIndex::completes_marker(marker_max, start_count - 1) {
                    curr_cold.raw_value = 0.0;
                }
                *curr_value = curr_cold.raw_value;
            }
            index += s;

            // Diagonal item last; pinned to exactly 0 when complete, like the
            // off-diagonal cells above (`weight_consumed` is an f32 sum and need not equal
            // the covariate's total weight bitwise).
            let diag_raw = if CompletionIndex::completes_marker(
                estimates.completion.marker(s),
                start_count - 1,
            ) {
                0.0
            } else {
                1.0 - weight_consumed / covariate_statistics[s].weight
            };
            // Positive covariate weights (preprocessing drops zero-weight observations
            // and empty covariates) keep the share finite; a non-finite diagonal would
            // poison the NaN-intolerant kernels like any other stored value.
            debug_assert!(diag_raw.is_finite());
            let diag_cold = &mut estimates.cold[index];
            diag_cold.raw_value = diag_raw;
            diag_cold.weight = weight_consumed;
            estimates.values[index] = diag_cold.raw_value;
            index += 1;
        }

        // Mirror the freshly built triangle into the row-major copy.
        for r in 0..len {
            for s in r..len {
                let v = estimates.values[Estimates::compute_index((r, s), len)];
                estimates.values_row[Estimates::compute_row_index((r, s), len)] = v;
            }
        }

        estimates
    }
}
