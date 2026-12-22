//! Shared noise-clamping tolerance for the f32 post-preprocessing algorithms.
//!
//! The SD-censored fast path runs its entire inner loop in f32 and needs to
//! distinguish "this weight is exactly zero up to f32 round-off" from "this weight is
//! genuinely zero"; per-call-site interpretation lives next to each call. (Both
//! hazard-rate kernels instead track each group's last observation exactly, by remaining
//! weights that are 0 after it, which decides group death and lets them pin estimators,
//! at-risk masses and survivals to exact zeros.)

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
/// For unit weights this equals the count-based form `8 · n · u_32 ≈ n · 10⁻⁶`,
/// staying well below 1 (the weight of a single observation) for `n ≤ 10⁵`. Unlike the
/// count-based form it is invariant under rescaling all weights by a positive constant,
/// matching the scale invariance of the Kaplan-Meier and least-squares estimators the
/// kernels compute: externally normalized weights (e.g. summing to 1) no longer trip
/// the exhausted-weight shortcuts on cells that still hold real observations.
///
/// In code we multiply by `f32::EPSILON` (= `2^-23` = `2 · u_32`); the 8× margin absorbs
/// the factor-of-2 between `f32::EPSILON` and `u_32` either way.
#[inline]
pub fn weight_noise_floor(total_weight: f32) -> f32 {
    // Constants first: `8.0 * total_weight` can exceed the range of f32.
    total_weight * (8.0 * f32::EPSILON)
}
