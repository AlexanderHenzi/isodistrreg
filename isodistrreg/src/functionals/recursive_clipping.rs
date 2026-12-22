use crate::functionals::{CauchyMeanValueFunctional, Functional};
#[cfg(feature = "partial-order")]
use crate::partial_order::{BitSet, next_lower_set};
use crate::structures::Observation;
use num_traits::Float as NumFloat;
#[cfg(feature = "partial-order")]
use std::collections::HashMap;
#[cfg(feature = "partial-order")]
use std::mem;
use std::ops::Range;

/// Packed-triangle index for cell `(r, s)` with `r <= s`.
#[inline]
fn index(r: usize, s: usize) -> usize {
    s * (s + 1) / 2 + r
}

/// Clip a value to the bounds from its splits, which are infinite if there was no defined split.
///
/// An undefined value without bounds stays undefined, while `max` and `min` would ignore the NaN
/// and return an infinite bound.
#[inline]
fn clip<V: NumFloat>(value: V, lower: V, upper: V) -> V {
    if value.is_nan() && lower == V::neg_infinity() && upper == V::infinity() {
        value
    } else {
        value.max(lower).min(upper)
    }
}

pub struct ClippingWrapper<F: Functional>(F);
impl<F: Functional> ClippingWrapper<F> {
    pub fn new(functional: F) -> Self {
        Self(functional)
    }
}

impl<F: Functional> CauchyMeanValueFunctional for ClippingWrapper<F> {
    type Censoring = F::Censoring;
    type Response = F::Response;
    type Value = F::Value;

    /// The clipped value for this block's range.
    type Block = F::Value;
    /// Packed lower triangle indexed by absolute group indices: cell `(r, s)` (with `r <= s`)
    /// is at `s * (s + 1) / 2 + r`. Cells live for the duration of one algorithm run.
    type Shared = Vec<F::Value>;

    fn init_shared(&self, n_groups: usize) -> Self::Shared {
        vec![F::Value::nan(); n_groups * (n_groups + 1) / 2]
    }

    fn singleton_block<G, I>(
        &self,
        group: usize,
        get_data: &G,
        shared: &mut Self::Shared,
    ) -> Self::Block
    where
        G: Fn(usize) -> I + Clone,
        I: Iterator<Item = Observation<(), Self::Response, Self::Censoring>> + Clone,
    {
        let value = self.0.evaluate(get_data(group));
        shared[index(group, group)] = value;
        value
    }

    fn merge_blocks<G, I>(
        &self,
        left: &mut Self::Block,
        left_range: Range<usize>,
        _right: Self::Block,
        right_range: Range<usize>,
        get_data: &G,
        shared: &mut Self::Shared,
    ) where
        G: Fn(usize) -> I + Clone,
        I: Iterator<Item = Observation<(), Self::Response, Self::Censoring>> + Clone,
    {
        debug_assert_eq!(left_range.end, right_range.start);

        // Fill the rectangle `(r, s)` with `r ∈ [left.start, left.end]` and
        // `s ∈ [left.end + 1, right.end]`, in increasing length so every dependency lies either in
        // a previously-built sub-triangle (left/right) or in a rectangle cell already filled in an
        // earlier iteration of this loop.
        for length in 2..=((right_range.end - 1) - left_range.start + 1) {
            for r in left_range.start..=left_range.end - 1 {
                let s = r + length - 1;
                if s < (left_range.end - 1) + 1 || s > (right_range.end - 1) {
                    continue;
                }

                let raw = self.0.evaluate((r..=s).flat_map(get_data));

                let (mut lower, mut upper) = (F::Value::neg_infinity(), F::Value::infinity());
                for k in r..s {
                    let l = shared[index(r, k)];
                    let r = shared[index(k + 1, s)];
                    // A split with an undefined side imposes no clipping
                    // constraint, and depending on the functional, the number
                    // of elements needed to compute a value can be > 1, such
                    // as with the sample variance. NaN-ignoring min/max would
                    // instead pin the value to the defined side.
                    if l.is_nan() || r.is_nan() {
                        continue;
                    }
                    lower = lower.max(l.min(r));
                    upper = upper.min(l.max(r));
                }

                shared[index(r, s)] = clip(raw, lower, upper);
            }
        }

        *left = shared[index(left_range.start, right_range.end - 1)];
    }

    fn block_value(&self, block: &Self::Block) -> Self::Value {
        *block
    }

    fn undefined_blocks_fit<D: crate::structures::Direction, G, I>(
        &self,
        n_groups: usize,
        get_data: &G,
    ) -> Option<Vec<Self::Value>>
    where
        G: Fn(usize) -> I + Clone,
        I: Iterator<Item = Observation<(), Self::Response, Self::Censoring>> + Clone,
    {
        // Reconstruct the grouped data with the group index as covariate and run the
        // max-min definition with the *inner* functional — the definition performs the
        // clipping itself, so a `ClippingWrapper(F)` fast fit is defined to match
        // `algorithm_pre_sorted_definition(F)`. Only reached when a block value is NaN,
        // so the O(n³) triangle never burdens the NaN-free production path.
        let data: Vec<Observation<usize, Self::Response, Self::Censoring>> = (0..n_groups)
            .flat_map(|g| {
                get_data(g).map(move |o| Observation {
                    x: g,
                    y: o.y,
                    observed: o.observed,
                    weight: o.weight,
                })
            })
            .collect();
        Some(
            crate::total_order::functionals::algorithm_pre_sorted_definition::<D, F, usize>(
                data, &self.0,
            ),
        )
    }

    /// The recursively clipped value RKM_S of the evaluation set S = `elements`:
    ///
    /// ```text
    /// RKM_S = clamp( F(S), max_{(L,U) ∈ P_S} min(RKM_L, RKM_U),
    ///                      min_{(L,U) ∈ P_S} max(RKM_L, RKM_U) )
    /// ```
    ///
    /// where P_S are the two-block partitions of S into a (globally extendable) lower
    /// part and upper part. `next_lower_set` enumerates the induced lower sets A of S; the
    /// pairs (A, S∖A) are exactly the nondegenerate P_S by the canonical-witness lemma: a
    /// global pair (L, U) with S∩L = A, S∩U = S∖A exists iff down(A) ∩ up(S∖A) = ∅,
    /// which holds for every induced lower set (witnesses L₀ = down(A), U₀ = up(S∖A)).
    /// Skipping the empty and full lower sets is the RKM_∅-undefined convention shared with
    /// the chain reference (`total_order::stochastic_dominance::censored::definition`);
    /// the recursion runs on clipped (RKM) values via the cache, and NaN sides impose
    /// no constraint. The literal u64-mask implementation of the same recursion lives
    /// in `partial_order::algorithm::definition` and is differentially compared in
    /// `partial_order::algorithm::test`.
    ///
    /// The sets nest as deeply as S has elements, so the sets that wait for the value of a
    /// part are kept on the heap instead of on the call stack.
    #[cfg(feature = "partial-order")]
    fn evaluate_partial_order<
        const B: usize,
        G: Fn(usize) -> I + Clone,
        I: Iterator<Item = Observation<(), Self::Response, Self::Censoring>> + Clone,
    >(
        &self,
        elements: &BitSet<B>,
        successors_inclusive: &[BitSet<B>],
        _predecessors: &[BitSet<B>],
        get_data: &G,
        cache: &mut HashMap<BitSet<B>, F::Value>,
    ) -> F::Value {
        if let Some(result) = cache.get(elements) {
            return *result;
        }

        let mut waiting = Vec::new();
        let mut current = PartialClipping::new(elements.clone(), successors_inclusive);
        loop {
            if let Some(part) = current.advance(successors_inclusive, cache) {
                waiting.push(mem::replace(
                    &mut current,
                    PartialClipping::new(part, successors_inclusive),
                ));
                continue;
            }

            let unclipped_value = self.0.evaluate(current.elements.iter().flat_map(get_data));
            let value = clip(unclipped_value, current.lower_bound, current.upper_bound);
            cache.insert(current.elements, value);

            match waiting.pop() {
                Some(parent) => current = parent,
                None => return value,
            }
        }
    }
}

/// A set whose clipping bounds are being collected, one split at a time.
#[cfg(feature = "partial-order")]
struct PartialClipping<const B: usize, V> {
    elements: BitSet<B>,
    /// Lower part of the split to process next; empty once all splits are done.
    lower_set: BitSet<B>,
    lower_bound: V,
    upper_bound: V,
}

#[cfg(feature = "partial-order")]
impl<const B: usize, V: crate::Float> PartialClipping<B, V> {
    fn new(elements: BitSet<B>, successors_inclusive: &[BitSet<B>]) -> Self {
        // The first lower set is `elements` itself, which gives no split
        let lower_set = next_lower_set(&elements, &elements, successors_inclusive);
        Self {
            elements,
            lower_set,
            lower_bound: V::neg_infinity(),
            upper_bound: V::infinity(),
        }
    }

    /// Process splits until one has a part whose value is not cached yet, and return that part.
    ///
    /// Returns `None` once the bounds cover every split.
    fn advance(
        &mut self,
        successors_inclusive: &[BitSet<B>],
        cache: &HashMap<BitSet<B>, V>,
    ) -> Option<BitSet<B>> {
        while !self.lower_set.is_empty() {
            let Some(&lower_set_value) = cache.get(&self.lower_set) else {
                return Some(self.lower_set.clone());
            };
            if !lower_set_value.is_nan() {
                let upper_set = self.elements.difference(&self.lower_set);
                let Some(&upper_set_value) = cache.get(&upper_set) else {
                    return Some(upper_set);
                };
                if !upper_set_value.is_nan() {
                    let lowest = lower_set_value.min(upper_set_value);
                    let highest = lower_set_value.max(upper_set_value);

                    self.lower_bound = self.lower_bound.max(lowest);
                    self.upper_bound = self.upper_bound.min(highest);
                }
            }
            self.lower_set = next_lower_set(&self.elements, &self.lower_set, successors_inclusive);
        }
        None
    }
}

#[cfg(test)]
mod test {
    use crate::functionals::{
        CauchyMeanValueFunctional, ClippingWrapper, ExpectedShortfall, Variance,
    };
    use crate::structures::Observation;

    /// A split with an undefined (NaN) side imposes no clipping constraint: the raw
    /// merged value passes through. Var{5,1,2} = 13/3 over groups {5} (undefined)
    /// and {1, 2}.
    #[test]
    fn merge_skips_undefined_splits() {
        let obs = |y: f64| Observation {
            x: (),
            y,
            observed: (),
            weight: 1.0f64,
        };
        let groups = [vec![obs(5.0)], vec![obs(1.0), obs(2.0)]];
        let get_data = |g: usize| groups[g].clone().into_iter();

        let functional = ClippingWrapper::new(Variance::new());
        let got = functional.evaluate_total_order(0..2, &get_data);
        assert!((got - 13.0 / 3.0).abs() < 1e-12, "{got}");
    }

    /// Expected shortfall at 0.26 needs four observations. Smaller blocks are undefined and
    /// may not affect the block that has enough of them: {1, 2, 3, 4} has (1 + 0.04 * 2) / 1.04.
    #[test]
    fn undefined_blocks_stay_undefined() {
        let get_data = |g: usize| {
            std::iter::once(Observation {
                x: (),
                y: g as f64 + 1.0,
                observed: (),
                weight: 1.0,
            })
        };
        let functional = ClippingWrapper::new(ExpectedShortfall::new(0.26));
        for n in 1..=3 {
            let value = functional.evaluate_total_order(0..n, &get_data);
            assert!(value.is_nan(), "{n}: {value}");
        }
        let value = functional.evaluate_total_order(0..4, &get_data);
        assert!((value - 1.08 / 1.04).abs() < 1e-12, "{value}");
    }

    /// The same for the partial-order evaluation and the regression that is built on it. After
    /// the first four of the six covariates, the last two are too few to have a value.
    #[cfg(feature = "partial-order")]
    #[test]
    fn undefined_sets_stay_undefined() {
        use crate::partial_order::tonic_regression_pre_sorted;
        use crate::structures::Increasing;

        let functional = ClippingWrapper::new(ExpectedShortfall::new(0.26));
        let chain: Vec<_> = (1..6).map(|i| (i - 1, i)).collect();
        let fitted = tonic_regression_pre_sorted::<Increasing, _, f64>(
            [1.0, 2.0, 3.0, 4.0, 5.0, 6.0].into_iter(),
            &chain,
            &functional,
        );
        for value in fitted {
            assert!((value - 1.08 / 1.04).abs() < 1e-12, "{value}");
        }
    }
}
