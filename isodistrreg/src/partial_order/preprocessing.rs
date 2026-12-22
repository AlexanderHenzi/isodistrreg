use crate::Float;
use crate::error::Error;
use crate::partial_order::CensoredContext;
use crate::partial_order::structures::{CovariateGroups, PartialOrder, UncensoredContext};
use crate::routines::{argsort_indices_unstable_by, argsort_unstable_by, lexicographic_cmp};
use crate::structures::Increasing;
use itertools::Itertools;
use std::cmp::Ordering;
use std::collections::HashMap;

pub fn validate<X: Float, Y: Float, W: Float>(
    covariates: &[X],
    responses: &[Y],
    censoring: Option<&[bool]>,
    weights: Option<&[W]>,
    covariate_order: &CovariateGroups,
) -> Result<usize, Error> {
    if !covariate_order.is_consistent() {
        return Err(Error::CovariateOrderInconsistency);
    }

    let n = crate::preprocessing::validate(
        covariates.chunks_exact(covariate_order.dimension),
        responses,
        censoring,
        weights,
    )?;

    if covariates.len() != n * covariate_order.dimension {
        return Err(Error::IncompatibleShapes {
            covariate_len: covariates.len(),
            response_len: responses.len(),
            weight_len: weights.map(|slice| slice.len()),
            y_observed_len: censoring.map(|slice| slice.len()),
        });
    }

    Ok(n)
}

#[must_use]
pub fn preprocess_uncensored<X: Float, Y: Float, W: Float>(
    covariates: &[X],
    responses: &[Y],
    weights: &[W],
    covariate_groups: &CovariateGroups,
) -> UncensoredContext<X, Y> {
    // Convert the covariates such that they become comparable component-wise
    let covariates: Vec<_> = covariates
        .chunks_exact(covariate_groups.dimension)
        .flat_map(|covariate| unify_group_orders(covariate, covariate_groups))
        .collect();
    // Aggregate duplicates: unique covariates, and sorted (covariate, response, weight) tuples
    group_by_covariate_uncensored(&covariates, responses, weights, covariate_groups.dimension)
}

#[must_use]
pub fn preprocess_censored<X: Float, Y: Float, W: Float>(
    x: &[X],
    y: &[Y],
    observed: &[bool],
    weight: &[W],
    covariate_groups: &CovariateGroups,
) -> CensoredContext<X, Y> {
    // Convert the covariates such that they become comparable component-wise
    let x_converted: Vec<_> = x
        .chunks_exact(covariate_groups.dimension)
        .flat_map(|covariate| unify_group_orders(covariate, covariate_groups))
        .collect();
    // Canonicalize signed zeros (`-0.0 + 0.0 == +0.0`, every other value is unchanged). The sort
    // uses `total_cmp`, which would place a censoring at -0.0 before an event at +0.0 although
    // events come first among equal responses.
    let y: Vec<_> = y.iter().map(|&y| y + Y::zero()).collect();
    // Aggregate duplicates: unique covariates, and sorted (covariate, response, weight) tuples
    group_by_covariate_censored(
        &x_converted,
        &y,
        observed,
        weight,
        covariate_groups.dimension,
    )
}

/// Modify the covariate data such that the covariates can be compared component-wise.
///
/// Groups of covariates should be treated together if their values are interchangeable. We simplify
/// downstream logic by converting the covariate groups such that their ordering can be determined
/// by a component-wise comparison.
pub fn unify_group_orders<X: Float>(
    covariate: &[X],
    covariate_groups: &CovariateGroups,
) -> impl Iterator<Item = X> {
    let mut result = Vec::with_capacity(covariate.len());

    // Re-organize (within each group) the values such that we can compare them component-wise
    // after, independent of the initial order constraint on the group.
    for (order, columns) in &covariate_groups.groups {
        let group_elements = columns.iter().map(|&c| covariate[c]);
        match order {
            PartialOrder::ComponentWise => {
                // Do not modify the group elements - we compare them element-wise as they are
                result.extend(group_elements);
            }
            PartialOrder::StochasticDominance => {
                // Sort the elements within the group descending
                let previous_len = result.len();
                result.extend(group_elements);
                result[previous_len..].sort_unstable_by(|l, r| r.total_cmp(l));
            }
            PartialOrder::IncreasingConvexOrder => {
                // Sort the elements within the group descending
                let previous_len = result.len();
                result.extend(group_elements);
                result[previous_len..].sort_unstable_by(|l, r| r.total_cmp(l));
                // ... and compute their cumulative sum
                cumulative_sum(&mut result[previous_len..]);
            }
        }
    }

    result
        .into_iter()
        .chain(covariate_groups.ungrouped.iter().map(|&c| covariate[c]))
}

/// Replace each value with the sum of all values up to and including it.
///
/// The sums get compared between covariates. Decimal fractions have no exact binary
/// representation, so sums that should be equal, such as 0.6 + 0.2 and 0.7 + 0.1, can differ in
/// their last bits however accurately they are computed. Hence each sum is rounded to a number
/// of decimals that leaves out those bits.
fn cumulative_sum<X: Float>(values: &mut [X]) {
    // Significant digits to keep, of the 15 that survive a conversion to f64
    const DIGITS: f64 = 13.0;
    // An f32 is too coarse for this rounding: seven digits do not tell sums of ordinary data
    // apart. Read it as the shortest decimal number that it represents, which f64 sums keep.
    let widen = |value: X| {
        if size_of::<X>() == size_of::<f64>() {
            value.to_f64().unwrap()
        } else {
            value.to_f32().unwrap().to_string().parse().unwrap()
        }
    };

    let Some((first, rest)) = values.split_first_mut() else {
        return;
    };
    let mut sum: f64 = widen(*first);
    // The rounding errors scale with the largest number that entered the sum
    let mut magnitude = sum.abs();
    for value in rest {
        let term = widen(*value);
        sum += term;
        magnitude = magnitude.max(term.abs()).max(sum.abs());

        let scale = 10.0_f64.powi((DIGITS - magnitude.log10().ceil()) as i32);
        // Large sums are not rounded to tens, which keeps those of whole numbers exact. The
        // scale is infinite for magnitudes close to zero.
        let rounded = if scale >= 1.0 && scale.is_finite() {
            (sum * scale).round() / scale
        } else {
            sum
        };
        *value = X::from(rounded).unwrap();
    }
}

/// Group rows of X; for each unique covariate row keep all responses and sum of weights.
fn group_by_covariate_uncensored<X: Float, Y: Float, W: Float>(
    covariates: &[X],
    responses: &[Y],
    weights: &[W],
    covariate_dimension: usize,
) -> UncensoredContext<X, Y> {
    let n_max = responses.len();
    debug_assert_eq!(covariates.len(), n_max * covariate_dimension);

    // Sort by covariate, response and censoring to copy deduplicating, building a covariate index

    let get_cdf = |i| &covariates[i * covariate_dimension..(i + 1) * covariate_dimension];
    // Zero-weight observations are dropped before anything is aggregated (or even
    // sorted): they carry no statistical information, create no thresholds, and a
    // covariate row whose observations all have zero weight does not enter the grid.
    // `validate` has rejected negative and non-finite weights, so `> 0` is exactly
    // "nonzero". With everything dropped, the returned context is empty (the caller
    // builds the empty fit).
    let covariate_order = argsort_indices_unstable_by::<Increasing, _>(
        |a, b| {
            lexicographic_cmp(get_cdf(a), get_cdf(b)).then(responses[a].total_cmp(&responses[b]))
        },
        (0..n_max).filter(|&i| weights[i] > W::zero()).collect(),
    );
    if covariate_order.is_empty() {
        return UncensoredContext {
            x: Vec::with_capacity(0),
            x_weight: Vec::with_capacity(0),
            y: Vec::with_capacity(0),
            weight: Vec::with_capacity(0),
            x_indices: Vec::with_capacity(0),
            thresholds: Vec::with_capacity(0),
        };
    }

    // Caller-supplied weights live in `W`. The partial-order solver runs in `f64`, so we
    // narrow each weight once on read and accumulate in `f64` from here on.
    let weight_f64 = |i: usize| weights[i].to_f64().unwrap();

    let n_initial_covariates = covariates.len() / covariate_dimension;
    // Unique, sorted covariates
    let mut sorted_covariates = Vec::with_capacity(n_initial_covariates);
    // Observation weight aggregated by covariate
    let mut total_weight_per_covariate: Vec<f64> = Vec::with_capacity(n_initial_covariates);
    // Response value sorted by covariate (first) and response (second), their combination is unique
    let mut sorted_responses = Vec::with_capacity(covariates.len());
    // Weight values aggregated by sorted covariate (first) and response (second)
    let mut sorted_weights: Vec<f64> = Vec::with_capacity(covariates.len());
    // For each observation, the index in which the covariate is stored, by the same order
    let mut covariate_indices = Vec::with_capacity(n_max);

    // First item
    let read_index = covariate_order[0];
    sorted_covariates.extend_from_slice(get_cdf(read_index));
    total_weight_per_covariate.push(0.0);
    sorted_responses.push(responses[read_index]);
    sorted_weights.push(weight_f64(read_index));
    covariate_indices.push(0);

    // Remaining items
    for read_index in covariate_order.into_iter().skip(1) {
        let nr_unique = sorted_covariates.len() / covariate_dimension;
        let last = &sorted_covariates[(nr_unique - 1) * covariate_dimension..];
        if get_cdf(read_index) != last {
            // a new covariate

            // from last iteration, collect weight
            let last_w = *sorted_weights.last().unwrap();
            *total_weight_per_covariate.last_mut().unwrap() += last_w;

            // this iteration, add the new data
            sorted_covariates.extend_from_slice(get_cdf(read_index));
            total_weight_per_covariate.push(0.0);
            sorted_responses.push(responses[read_index]);
            sorted_weights.push(weight_f64(read_index));
            covariate_indices.push(nr_unique);
        } else if responses[read_index] != *sorted_responses.last().unwrap() {
            // same covariate, but new response

            // from last iteration, collect weight
            let last_w = *sorted_weights.last().unwrap();
            *total_weight_per_covariate.last_mut().unwrap() += last_w;

            // this iteration, add the new data
            sorted_responses.push(responses[read_index]);
            sorted_weights.push(weight_f64(read_index));
            covariate_indices.push(nr_unique - 1); // still the old index
        } else {
            // same covariate and response, just increment the weight
            *sorted_weights.last_mut().unwrap() += weight_f64(read_index);
        }

        let nr_covariates = total_weight_per_covariate.len();
        assert_eq!(sorted_covariates.len(), nr_covariates * covariate_dimension);
        assert_eq!(total_weight_per_covariate.len(), nr_covariates);
        let nr_observations = sorted_responses.len();
        assert_eq!(sorted_responses.len(), nr_observations);
        assert_eq!(sorted_weights.len(), nr_observations);
        assert_eq!(covariate_indices.len(), nr_observations);
    }
    {
        let last_w = *sorted_weights.last().unwrap();
        *total_weight_per_covariate.last_mut().unwrap() += last_w;
    }
    debug_assert!({
        let total_weight = sorted_weights.iter().sum::<f64>();
        (total_weight_per_covariate.iter().sum::<f64>() - total_weight).abs() <= 1e-9 * total_weight
    });
    // Gets stored in the final Fit struct, so let's not waste space
    sorted_covariates.shrink_to_fit();

    for (c, tw) in total_weight_per_covariate.iter().enumerate() {
        let check = covariate_indices
            .iter()
            .zip(sorted_weights.iter())
            .filter(|&(&cc, _)| cc == c)
            .map(|(_, &w)| w)
            .sum::<f64>();
        debug_assert!((check - tw).abs() <= 1e-9 * tw);
    }

    let order = argsort_unstable_by::<Increasing, _>(
        |l, r| sorted_responses[l].total_cmp(&sorted_responses[r]),
        sorted_responses.len(),
    );
    let (responses, weights, covariate_indices) = order
        .into_iter()
        .map(|i| (sorted_responses[i], sorted_weights[i], covariate_indices[i]))
        .collect::<(Vec<_>, Vec<f64>, Vec<_>)>();
    let thresholds = responses.iter().copied().dedup().collect();

    for (c, tw) in total_weight_per_covariate.iter().enumerate() {
        let check = covariate_indices
            .iter()
            .zip(weights.iter())
            .filter(|&(&cc, _)| cc == c)
            .map(|(_, &w)| w)
            .sum::<f64>();
        debug_assert!((check - tw).abs() <= 1e-9 * tw);
    }

    // Gets stored in the final Fit struct, so let's not waste space
    sorted_covariates.shrink_to_fit();

    UncensoredContext {
        x: sorted_covariates,
        x_weight: total_weight_per_covariate,
        y: responses,
        weight: weights,
        x_indices: covariate_indices,
        thresholds,
    }
}

#[derive(Clone, Copy, Debug)]
struct ObsTmp {
    /// row in the *original* covariate matrix
    x_row: usize,
    /// index into `thresholds` (a.k.a. \( \tau \))
    threshold: usize,
    observed: bool,
    /// Weight in `f64` — converted on read from the caller's `W`.
    weight: f64,
}

/// 1) sorts by (response, censoring, covariate), discards initial censored rows,
///    builds unique response thresholds and stores threshold indices;
/// 2) deduplicates covariates (multi-dim) by value (lexicographic);
/// 3) re-sorts by (threshold/response, censoring) and deduplicates again.
fn group_by_covariate_censored<X: Float, Y: Float, W: Float>(
    x: &[X],
    y: &[Y],
    observed: &[bool],
    weight: &[W],
    dimension: usize,
) -> CensoredContext<X, Y> {
    let n = y.len();
    debug_assert_eq!(observed.len(), n);
    debug_assert_eq!(weight.len(), n);
    debug_assert_eq!(x.len(), n * dimension);

    let get_cdf = |i| &x[i * dimension..(i + 1) * dimension];

    // -------------------------------------------------------------------------
    // 1) Sort by (response, censoring, covariate). Drop all initial censored obs.
    //    Build thresholds and store threshold index per observation.
    // -------------------------------------------------------------------------

    // Zero-weight observations are dropped before anything is aggregated or sorted
    // (see `group_by_covariate_uncensored`); with no positive-weight events left, the
    // all-censored branch below returns the empty context.
    let response_order = argsort_indices_unstable_by::<Increasing, _>(
        |i, j| {
            y[i].total_cmp(&y[j])
                .then(observed[i].cmp(&observed[j]).reverse())
                .then_with(|| lexicographic_cmp(get_cdf(i), get_cdf(j)))
        },
        (0..n).filter(|&i| weight[i] > W::zero()).collect(),
    );

    // Find first uncensored in the (response, censoring, covariate)-sorted order.
    let mut first_uncensored_pos = None;
    for (pos, &idx) in response_order.iter().enumerate() {
        if observed[idx] {
            first_uncensored_pos = Some(pos);
            break;
        }
    }

    // If everything is censored, all thresholds are empty and we discard everything.
    let Some(start) = first_uncensored_pos else {
        return CensoredContext {
            x: Vec::with_capacity(0),
            y: Vec::with_capacity(0),
            y_observed: Vec::with_capacity(0),
            weight: Vec::with_capacity(0),
            x_unique: Vec::with_capacity(0),
            x_weight: Vec::with_capacity(0),
            thresholds: Vec::with_capacity(0),
        };
    };

    let mut thresholds = Vec::with_capacity(n - start);
    let mut obs = Vec::with_capacity(n - start);

    // Helper: push (or merge) an observation in the current sorted stream.
    let push_or_merge = |o: ObsTmp, obs: &mut Vec<ObsTmp>| {
        if let Some(last) = obs.last_mut()
            && last.x_row == o.x_row
            && last.threshold == o.threshold
            && last.observed == o.observed
        {
            last.weight += o.weight;
        } else {
            obs.push(o);
        }
    };

    for &data_idx in &response_order[start..] {
        // Update thresholds only on *uncensored* response changes.
        if observed[data_idx] && thresholds.last().copied() != Some(y[data_idx]) {
            thresholds.push(y[data_idx]);
        }

        // Map censored obs to the neighboring (previous / lower-or-equal) uncensored threshold index.
        // This matches the 1D reference implementation: censored -> current last threshold.
        let threshold_index = thresholds.len().saturating_sub(1);

        // Note: after discarding initial censored observations, `thresholds` is non-empty here.
        debug_assert!(!thresholds.is_empty());

        push_or_merge(
            ObsTmp {
                x_row: data_idx,
                threshold: threshold_index,
                observed: observed[data_idx],
                // Narrow once on read; the solver downstream is `f64`.
                weight: weight[data_idx].to_f64().unwrap(),
            },
            &mut obs,
        );
    }

    // -------------------------------------------------------------------------
    // 2) Sort by covariate and deduplicate covariate rows by value.
    //    Build mapping original cov_row -> unique covariate index.
    // -------------------------------------------------------------------------

    // Only consider covariate rows that survived step 1.
    let mut cov_rows: Vec<usize> = obs.iter().map(|o| o.x_row).collect();
    cov_rows.sort_unstable();
    cov_rows.dedup();

    cov_rows.sort_unstable_by(|&i, &j| lexicographic_cmp(get_cdf(i), get_cdf(j)));

    let mut unique_covariates = Vec::with_capacity(cov_rows.len() * dimension);
    let mut cov_row_to_unique: HashMap<usize, usize> = HashMap::with_capacity(cov_rows.len());

    let mut last_row: Option<usize> = None;
    let mut current_unique = usize::MAX;

    for &row in &cov_rows {
        if last_row.is_none()
            || lexicographic_cmp(get_cdf(row), get_cdf(last_row.unwrap())) != Ordering::Equal
        {
            unique_covariates.extend_from_slice(&x[row * dimension..(row + 1) * dimension]);
            current_unique = unique_covariates.len() / dimension - 1;
            last_row = Some(row);
        }
        cov_row_to_unique.insert(row, current_unique);
    }

    // Rewrite observations to refer to the unique covariate index (not the original row).
    for o in &mut obs {
        o.x_row = *cov_row_to_unique.get(&o.x_row).unwrap();
    }

    // -------------------------------------------------------------------------
    // 3) Final sort by (threshold/response, censoring) again, then deduplicate.
    //    Also compute total weight per unique covariate.
    // -------------------------------------------------------------------------

    let mut order: Vec<usize> = (0..obs.len()).collect();
    order.sort_unstable_by(|&l, &r| {
        obs[l]
            .threshold
            .cmp(&obs[r].threshold)
            .then(obs[l].observed.cmp(&obs[r].observed).reverse())
            .then(obs[l].x_row.cmp(&obs[r].x_row))
    });

    let mut out_threshold_idx: Vec<usize> = Vec::with_capacity(obs.len());
    let mut out_observed: Vec<bool> = Vec::with_capacity(obs.len());
    let mut out_weight: Vec<f64> = Vec::with_capacity(obs.len());
    let mut out_cov_idx: Vec<usize> = Vec::with_capacity(obs.len());

    for &k in &order {
        let o = obs[k];
        if let Some(last_i) = out_threshold_idx.len().checked_sub(1)
            && out_threshold_idx[last_i] == o.threshold
            && out_observed[last_i] == o.observed
            && out_cov_idx[last_i] == o.x_row
        {
            out_weight[last_i] += o.weight;
        } else {
            out_threshold_idx.push(o.threshold);
            out_observed.push(o.observed);
            out_weight.push(o.weight);
            out_cov_idx.push(o.x_row);
        }
    }

    let nr_unique_cov = unique_covariates.len() / dimension;
    let mut covariate_weight = vec![0.0_f64; nr_unique_cov];
    for (&c, &w) in out_cov_idx.iter().zip(out_weight.iter()) {
        covariate_weight[c] += w;
    }

    unique_covariates.shrink_to_fit();

    CensoredContext {
        x: out_cov_idx,
        y: out_threshold_idx,
        y_observed: out_observed,
        weight: out_weight,
        x_unique: unique_covariates,
        x_weight: covariate_weight,
        thresholds,
    }
}

#[cfg(test)]
mod test {
    use super::{preprocess_censored, preprocess_uncensored, unify_group_orders};
    use crate::Float;
    use crate::partial_order::CovariateGroups;

    /// -0.0 equals 0.0, so an observation censored at -0.0 is still at risk at an event at 0.0.
    #[test]
    fn censored_negative_zero_is_at_risk_at_zero() {
        let context = preprocess_censored(
            &[0.0; 6],
            &[-0.0, 0.0, 1.0],
            &[false, true, true],
            &[1.0; 3],
            &CovariateGroups::empty(2),
        );
        assert_eq!(context.thresholds, [0.0, 1.0]);
        assert_eq!(context.y, [0, 0, 1]);
        assert_eq!(context.y_observed, [true, false, true]);
        assert_eq!(context.x_weight, [3.0]);
    }

    /// Contexts from the preprocessing are valid.
    #[test]
    fn uncensored_contexts_validate() {
        let y = [1.0, 2.0, 3.0];
        for (x, dimension) in [
            (vec![0.0, 1.0, 2.0], 1),
            (vec![0.0, 0.0, 1.0], 1),
            (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2),
            (vec![1.0, 1.0, 0.0, 1.0, 1.0, 1.0], 2),
        ] {
            let groups = CovariateGroups::empty(dimension);
            preprocess_uncensored(&x, &y, &[1.0; 3], &groups).validate();
            preprocess_uncensored(&x, &y, &[0.0; 3], &groups).validate();
        }
    }

    /// The sums that the debug assertions compare are taken in different orders, and their
    /// rounding errors grow with the weights.
    #[test]
    fn large_weights_pass_the_debug_assertions() {
        let n = 200;
        let mix = |i: usize, bound: usize| (i * i * 7919 + i * 104_729) % bound;
        let x: Vec<_> = (0..n)
            .flat_map(|i| [(mix(i, 23) % 4) as f64, (mix(i, 29) % 4) as f64])
            .collect();
        let y: Vec<_> = (0..n).map(|i| mix(i, 1009) as f64).collect();
        let weights: Vec<_> = (0..n).map(|i| mix(i, 997) as f64 / 0.997 * 1e10).collect();
        let context = preprocess_uncensored(&x, &y, &weights, &CovariateGroups::empty(2));
        assert_eq!(context.n_covariate(), 16);
    }

    fn icx_sums<X: Float>(covariate: [X; 3]) -> Vec<X> {
        let groups = CovariateGroups::parse([("icx", [0, 1, 2])], 3).unwrap();
        unify_group_orders(&covariate, &groups).collect()
    }

    /// The exact partial sums of the first row are at most those of the second in both
    /// precisions, while plain running sums end with the opposite order in the last bit.
    #[test]
    fn icx_sums_keep_their_order() {
        let (lower, upper) = (icx_sums([1.2, 0.5, 0.3]), icx_sums([1.2, 0.6, 0.2]));
        assert!(lower.iter().zip(&upper).all(|(l, u)| l <= u));

        let (lower, upper) = (icx_sums([1.7_f32, 0.7, 0.2]), icx_sums([1.7_f32, 0.8, 0.1]));
        assert!(lower.iter().zip(&upper).all(|(l, u)| l <= u));
    }

    /// Decimal fractions have no exact binary representation, so equal sums of them can differ in
    /// both the binary inputs and their exact sums.
    #[test]
    fn equal_icx_sums_of_decimals_compare_equal() {
        for (l, u) in [
            ([0.6, 0.2, 0.0], [0.7, 0.1, 0.0]),
            ([0.4, 0.4, 0.0], [0.7, 0.1, 0.0]),
            ([0.9, 0.4, 0.4], [0.9, 0.7, 0.1]),
            ([0.8, 0.8, 0.8], [0.9, 0.8, 0.7]),
            ([0.3, 0.1, -0.4], [0.2, 0.2, -0.4]),
            ([1200.35, 0.25, -3.1], [1200.4, 0.2, -3.1]),
        ] {
            assert_eq!(icx_sums(l)[2], icx_sums(u)[2], "{l:?} {u:?}");
            let narrow = |row: [f64; 3]| icx_sums(row.map(|v| v as f32))[2];
            assert_eq!(narrow(l), narrow(u), "{l:?} {u:?}");
        }
        // Whole numbers stay exact
        assert_eq!(icx_sums([9e15, 1.0, 1.0]), [9e15, 9e15 + 1.0, 9e15 + 2.0]);
        assert_eq!(icx_sums([1e-310, 1e-310, 0.0]), [1e-310, 2e-310, 2e-310]);
    }

    /// Sums that differ in the seventh digit remain different in single precision.
    #[test]
    fn f32_icx_sums_keep_their_digits() {
        let (lower, upper) = (
            icx_sums([1000.25_f32, 234.75, 0.0]),
            icx_sums([1000.25_f32, 234.753, 0.0]),
        );
        assert!(lower[1] < upper[1], "{lower:?} {upper:?}");
        // The first is higher in the first value and lower in the sum
        let (left, right) = (
            icx_sums([1000.125_f32, 234.44, 0.0]),
            icx_sums([1000.123_f32, 234.443, 0.0]),
        );
        assert!(
            left[0] > right[0] && left[1] < right[1],
            "{left:?} {right:?}"
        );
    }

    #[test]
    fn icx_sums_of_infinite_values() {
        let infinity = f64::INFINITY;
        assert_eq!(icx_sums([1.0, infinity, 2.0]), [infinity; 3]);
        assert_eq!(icx_sums([-infinity, 1.0, 2.0]), [2.0, 3.0, -infinity]);
        assert_eq!(
            icx_sums([f32::MAX; 3]),
            [f32::MAX, f32::INFINITY, f32::INFINITY]
        );
    }
}
