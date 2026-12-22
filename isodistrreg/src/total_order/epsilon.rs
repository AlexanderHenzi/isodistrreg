//! Size of the round-off in the f32 weight arithmetic of the total-order kernels.
//!
//! The kernels do not compare against it: whether all mass of a group of observations has
//! been consumed is decided combinatorially, by observation counts and by the index of the
//! group's last observation. It is reported with a fit, as
//! [`QualityIndicators::epsilon`](crate::total_order::QualityIndicators::epsilon).

/// Dynamic f32-noise floor for running sums and differences of observation weights
/// totalling `total_weight`.
///
/// The algorithms maintain running sums and differences of f32 weights. A Wilkinson-style
/// worst-case error bound for such accumulations is proportional to `u_32 · Σ|w_i|`
/// where `u_32 = 2^-24` is the formal unit roundoff — the error scales with the
/// magnitude of the weights, not with their count alone. We pick 8× the unit roundoff
/// for headroom:
///
///   `epsilon = 8 · Σw · u_32`
///
/// In code we multiply by `f32::EPSILON` (= `2^-23` = `2 · u_32`); the 8× margin absorbs
/// the factor-of-2 between `f32::EPSILON` and `u_32` either way.
///
/// An observation can weigh less than this and still take part in the fit: the weight
/// contract on `fit()` allows weights down to about `2^-24` of the total.
#[inline]
pub fn weight_noise_floor(total_weight: f32) -> f32 {
    // Constants first: `8.0 * total_weight` can exceed the range of f32.
    total_weight * (8.0 * f32::EPSILON)
}
