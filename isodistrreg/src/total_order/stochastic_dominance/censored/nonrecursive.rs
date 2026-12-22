use crate::error::Error;
use crate::preprocessing::validate;
use crate::structures::{Direction, ExecutionMode};
use itertools::{izip, multiunzip};
#[cfg(feature = "parallel")]
use rayon::prelude::*;
use std::cmp::Ordering;

/// Run `f` on a thread pool that exists only for this call.
///
/// The worker threads of rayon's global pool do not survive a `fork`, while the child process
/// inherits the pool as initialized: a parallel call there would wait for them forever if the
/// parent has made one before.
#[cfg(feature = "parallel")]
fn in_own_pool<R: Send>(f: impl FnOnce() -> R + Send) -> R {
    rayon::ThreadPoolBuilder::new()
        .build()
        .expect("failed to build rayon thread pool")
        .install(f)
}

/// Assume all unique, no duplicates
pub fn algorithm(
    x: &[f64],
    y: &[f64],
    observed: &[bool],
    weight: &[f64],
) -> Result<((usize, usize), Vec<f64>), Error> {
    #[cfg(feature = "parallel")]
    {
        in_own_pool(|| algorithm_inner(x, y, observed, weight))
    }
    #[cfg(not(feature = "parallel"))]
    {
        algorithm_inner(x, y, observed, weight)
    }
}

fn algorithm_inner(
    x: &[f64],
    y: &[f64],
    observed: &[bool],
    weight: &[f64],
) -> Result<((usize, usize), Vec<f64>), Error> {
    validate(x.as_chunks::<1>().0, y, Some(observed), Some(weight))?;

    // Check that covariate and responses are unique
    assert_eq!(
        {
            let mut clone = y.to_vec();
            clone.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
            clone.dedup();
            clone.len()
        },
        y.len(),
    );
    assert_eq!(
        {
            let mut clone = x.to_vec();
            clone.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
            clone.dedup();
            clone.len()
        },
        x.len(),
    );

    let AlgorithmInput {
        y: response,
        x: covariate,
        observed: observed_sorted,
        weight: weight_sorted,
        n_covariate,
        n_threshold,
    } = format_censored(x, y, observed, weight)?;

    // Zero-weight observations were dropped by `format_censored`; everything below
    // runs on the filtered length.
    let n = covariate.len();

    // Contains: (x index, y index, observed, weight), sorted by y index
    let data: Vec<_> = izip!(covariate, response, observed_sorted, weight_sorted).collect();
    let compute_survival_r = |r: usize| {
        let mut data_sub_filter = data
            .iter()
            .copied()
            .filter(|&(i, _, _, _)| i >= r)
            .collect::<Vec<_>>();
        debug_assert!(data_sub_filter.iter().all(|&(i, _, _, _)| i >= r));

        let mut survival_sy = Vec::with_capacity(n - r);
        for s in (r..n).rev() {
            debug_assert!(data_sub_filter.iter().all(|&(i, _, _, _)| i <= s));

            // Weighted Kaplan-Meier over the covariate cell [r, s]: the survival drops
            // at OBSERVED events by the event's share of the still-at-risk weight;
            // censored observations only leave the at-risk set. All weights are
            // positive (zero-weight observations are dropped in `format_censored`).
            let mut remaining_weight: f64 = data_sub_filter.iter().map(|&(_, _, _, w)| w).sum();
            let mut survival = 1.0;
            let survival_y = data_sub_filter
                .iter()
                .map(|&(_, j, o, w)| {
                    if o {
                        // `remaining_weight` is maintained by repeated subtraction, so it
                        // can drift a few ulps below `w` for the last at-risk observation;
                        // the true factor is then exactly 0, never negative.
                        survival *= (1.0 - w / remaining_weight).max(0.0);
                    }
                    remaining_weight -= w;
                    (j, survival)
                })
                .collect::<Vec<_>>();
            survival_sy.push(survival_y);
            data_sub_filter.retain(|&(i, _, _, _)| i != s);
        }
        survival_sy
    };

    #[cfg(feature = "parallel")]
    let mut survival_rsy = (0..n)
        .into_par_iter()
        .map(compute_survival_r)
        .collect::<Vec<_>>();
    #[cfg(not(feature = "parallel"))]
    let mut survival_rsy = (0..n).map(compute_survival_r).collect::<Vec<_>>();
    assert!(
        survival_rsy
            .iter()
            .flatten()
            .flatten()
            .all(|(_, s)| (0.0..=1.0).contains(s))
    );

    // let by_yrs: Vec<Vec<Vec<_>>> = (0..n).map(|j|
    //     (0..n).map(|r|
    //         (r..n).map(|s| {
    //             let y_values = &S_rsy[r][n - 1 - s];
    //             let result = y_values.binary_search_by_key(&j, |&(y, _)| y);
    //             match result {
    //                 Ok(index) => y_values[index].1,
    //                 Err(0) => 1.0,
    //                 Err(index) => y_values[index - 1].1,
    //             }
    //         }).collect()
    //     ).collect()
    // ).collect();

    // function of y, i and r
    let mut inner_term = (0..n)
        .rev()
        .map(|y_index| {
            (0..n)
                .map(|i| {
                    let map_fn = |r: &mut Vec<Vec<(usize, f64)>>| {
                        (i..n)
                            .map(|s| {
                                let relevant = &mut r[n - 1 - s];
                                relevant.pop_if(|(yy_index, _)| *yy_index > y_index);

                                match relevant.last() {
                                    Some(&(yy_index, value)) => {
                                        debug_assert!(yy_index <= y_index);
                                        value
                                    }
                                    None => 1.0,
                                }
                            })
                            .fold(f64::INFINITY, f64::min)
                    };
                    #[cfg(feature = "parallel")]
                    {
                        survival_rsy[0..=i]
                            .par_iter_mut()
                            .map(map_fn)
                            .collect::<Vec<_>>()
                    }
                    #[cfg(not(feature = "parallel"))]
                    {
                        survival_rsy[0..=i]
                            .iter_mut()
                            .map(map_fn)
                            .collect::<Vec<_>>()
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    inner_term.reverse();
    assert!(inner_term.iter().all(|x| (0..n).all(|r| {
        (r..n)
            .map(|i| x[i][r])
            .collect::<Vec<_>>()
            .windows(2)
            .all(|w| w[0] <= w[1])
    })));
    assert!(inner_term.iter().flatten().flatten().all(|v| v.is_finite()));

    // function of y and i
    let outer_term = inner_term.into_iter().map(|matrix| {
        matrix
            .into_iter()
            .enumerate()
            .map(|(i, rs)| rs.into_iter().take(i + 1).fold(f64::NEG_INFINITY, f64::max))
    });
    assert!(outer_term.clone().flatten().all(|v| v.is_finite()));

    let cdf = outer_term.flat_map(|s| s.map(|x| 1.0 - x)).collect();

    Ok(((n_covariate, n_threshold), cdf))
}

/// Input required to run the algorithm.
///
/// The covariate is always sorted itself.
#[derive(Clone)]
struct AlgorithmInput {
    /// Size `n_threshold`, potentially duplicate indices in `0..n_threshold`, sorted by response.
    y: Vec<usize>,
    /// Size n, indices in `0..n_covariate` sorted by response.
    x: Vec<usize>,
    /// Size n, sorted by response.
    observed: Vec<bool>,
    /// Size n, sorted by response.
    weight: Vec<f64>,

    /// Number of unique covariate values.
    n_covariate: usize,
    /// Number of unique response (threshold) values.
    n_threshold: usize,
}

fn format_censored(
    covariate: &[f64],
    response: &[f64],
    observed: &[bool],
    weights: &[f64],
) -> Result<AlgorithmInput, Error> {
    validate(
        covariate.as_chunks::<1>().0,
        response,
        Some(observed),
        Some(weights),
    )?;

    // Zero-weight observations carry no statistical information — drop them before
    // anything is aggregated, so neither their responses nor their covariates enter
    // the output. `validate` has rejected negative and non-finite weights, so `> 0`
    // is exactly "nonzero".
    let mut x_sorted_xywo = izip!(covariate, response, weights, observed)
        .map(|(&x, &y, &w, &o)| (x, y, w, o))
        .filter(|&(_, _, w, _)| w > 0.0)
        .collect::<Vec<_>>();
    let n = x_sorted_xywo.len();
    if n == 0 {
        return Ok(AlgorithmInput {
            y: Vec::with_capacity(0),
            x: Vec::with_capacity(0),
            observed: Vec::with_capacity(0),
            weight: Vec::with_capacity(0),
            n_covariate: 0,
            n_threshold: 0,
        });
    }
    x_sorted_xywo.sort_unstable_by(|l, r| {
        l.0.partial_cmp(&r.0)
            .unwrap()
            .then(l.3.cmp(&r.3).reverse())
            .then(l.1.total_cmp(&r.1))
    });

    let mut x_index = 0;
    let mut weights_grouped = vec![x_sorted_xywo[x_index].2];
    let mut x = vec![x_index];
    let mut from_covariate_index_to_data_index = vec![0];
    for i in 1..n {
        if x_sorted_xywo[i - 1].0 == x_sorted_xywo[i].0 {
            weights_grouped[x_index] += x_sorted_xywo[i].2;
        } else {
            x_index += 1;
            weights_grouped.push(x_sorted_xywo[i].2);
            from_covariate_index_to_data_index.push(i);
        }
        x.push(x_index);
    }
    debug_assert_eq!(x.len(), n);
    let n_covariate = weights_grouped.len();
    debug_assert_eq!(from_covariate_index_to_data_index.len(), n_covariate);

    let mut y_sorted_xywo = izip!(x_sorted_xywo, x)
        .map(|((_, y, w, o), x_index)| (x_index, y, w, o))
        .collect::<Vec<_>>();
    y_sorted_xywo.sort_by(|l, r| l.1.partial_cmp(&r.1).unwrap());
    let (response_groups, response_float, weight, observed): (Vec<_>, Vec<f64>, Vec<f64>, _) =
        multiunzip(y_sorted_xywo);

    let mut y_index = 0;
    let mut response = vec![y_index];
    for j in 1..n {
        if response_float[j - 1] < response_float[j] {
            y_index += 1;
        }
        response.push(y_index);
    }
    let n_threshold = y_index + 1;
    debug_assert_eq!(response.len(), n);

    Ok(AlgorithmInput {
        y: response,
        x: response_groups,
        observed,
        weight,
        n_covariate,
        n_threshold,
    })
}

pub fn algorithm_single<D: Direction, EM: ExecutionMode>(
    threshold: f64,
    x: &[f64],
    y: &[f64],
    observed: &[bool],
    weights: &[f64],
) -> Result<Vec<f64>, Error> {
    validate(x.as_chunks::<1>().0, y, Some(observed), Some(weights))?;

    let PreprocessingResult {
        below_threshold,
        from_covariate_index_to_data_index,
        cumulative_weight,
    } = format_censored_single(threshold, x, y, observed, weights)?;

    let n = from_covariate_index_to_data_index.len();
    assert_eq!(cumulative_weight.len(), n);
    assert!(
        from_covariate_index_to_data_index
            .iter()
            .all(|&i| i <= below_threshold.len())
    );

    let compute_survival_row = |r: usize| {
        (r..n)
            .map(|s| {
                let start_index = from_covariate_index_to_data_index[r];
                let end_index = if s < n - 1 {
                    from_covariate_index_to_data_index[s + 1]
                } else {
                    below_threshold.len()
                };

                let mut data_subset = Vec::from(&below_threshold[start_index..end_index]);
                // -0.0 and 0.0 are tied; the threshold filter leaves no NaN.
                data_subset.sort_unstable_by(|&(y_l, o_l, _), &(y_r, o_r, _)| {
                    y_l.partial_cmp(&y_r).unwrap().then(o_l.cmp(&o_r).reverse())
                });
                let mut total_weight = if r > 0 {
                    cumulative_weight[s] - cumulative_weight[r - 1]
                } else {
                    cumulative_weight[s]
                };

                data_subset.iter().fold(1.0, |mut s, &(_, o, w)| {
                    if o {
                        // `total_weight` comes from a cumulative-sum difference and is
                        // further maintained by repeated subtraction, so it can drift a
                        // few ulps below `w`; the true factor is then exactly 0.
                        s *= (1.0 - w / total_weight).max(0.0);
                    }
                    total_weight -= w;
                    s
                })
            })
            .collect()
    };

    #[cfg(feature = "parallel")]
    let survival_rs: Vec<Vec<_>> = if EM::PARALLEL {
        in_own_pool(|| (0..n).into_par_iter().map(compute_survival_row).collect())
    } else {
        (0..n).map(compute_survival_row).collect()
    };
    #[cfg(not(feature = "parallel"))]
    let survival_rs: Vec<Vec<_>> = (0..n).map(compute_survival_row).collect();
    assert!(
        survival_rs
            .iter()
            .flatten()
            .all(|s| (0.0..=1.0).contains(s))
    );

    type MinOrMax = fn(f64, f64) -> f64;
    let (outer_direction, inner_direction): (MinOrMax, MinOrMax) = match D::FORBIDDEN_ORDERING {
        Ordering::Less => (f64::max, f64::min),
        Ordering::Equal => panic!(),
        Ordering::Greater => (f64::min, f64::max),
    };

    let extremes = (0..n)
        .map(|i| {
            (0..=i)
                .map(|r| {
                    (i..n)
                        .map(|s| survival_rs[r][s - r])
                        .reduce(inner_direction)
                        .unwrap()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();

    let results = extremes
        .into_iter()
        .map(|r_values| r_values.into_iter().reduce(outer_direction).unwrap())
        .map(|s| 1.0 - s)
        .collect::<Vec<_>>();

    Ok(results)
}

struct PreprocessingResult {
    below_threshold: Vec<(f64, bool, f64)>,
    from_covariate_index_to_data_index: Vec<usize>,
    cumulative_weight: Vec<f64>,
}

fn format_censored_single(
    threshold: f64,
    x: &[f64],
    y: &[f64],
    observed: &[bool],
    weights: &[f64],
) -> Result<PreprocessingResult, Error> {
    validate(x.as_chunks::<1>().0, y, Some(observed), Some(weights))?;

    // Zero-weight observations are dropped before anything is aggregated — same
    // contract as `format_censored`.
    let mut x_sorted_xycw = izip!(x, y, observed, weights)
        .map(|(&x, &y, &c, &w)| (x, y, c, w))
        .filter(|&(_, _, _, w)| w > 0.0)
        .collect::<Vec<_>>();
    let n = x_sorted_xycw.len();
    if n == 0 {
        return Ok(PreprocessingResult {
            below_threshold: Vec::with_capacity(0),
            from_covariate_index_to_data_index: Vec::with_capacity(0),
            cumulative_weight: Vec::with_capacity(0),
        });
    }
    x_sorted_xycw.sort_unstable_by(|&(x_l, _, _, _), &(x_r, _, _, _)| x_l.total_cmp(&x_r));

    let mut below_threshold = vec![];

    let first = x_sorted_xycw[0];
    let mut weights_grouped = vec![first.3];
    let mut from_covariate_index_to_data_index = vec![below_threshold.len()];
    if x_sorted_xycw[0].1 <= threshold {
        below_threshold.push((first.1, first.2, first.3));
    }
    for i in 1..n {
        let current = x_sorted_xycw[i];

        if x_sorted_xycw[i - 1].0 == current.0 {
            // Same covariate
            weights_grouped[from_covariate_index_to_data_index.len() - 1] += current.3;
        } else {
            // New covariate
            below_threshold[*from_covariate_index_to_data_index.last().unwrap()..]
                .sort_unstable_by(|&(y_l, c_l, _), &(y_r, c_r, _)| {
                    y_l.total_cmp(&y_r).then(c_l.cmp(&c_r))
                });
            weights_grouped.push(current.3);
            from_covariate_index_to_data_index.push(below_threshold.len());
        }

        if current.1 <= threshold {
            below_threshold.push((current.1, current.2, current.3));
        }
    }

    let cumulative_weight: Vec<_> = weights_grouped
        .into_iter()
        .scan(0.0, |total, value| {
            *total += value;
            Some(*total)
        })
        .collect();

    debug_assert_eq!(
        from_covariate_index_to_data_index.len(),
        cumulative_weight.len()
    );

    Ok(PreprocessingResult {
        below_threshold,
        from_covariate_index_to_data_index,
        cumulative_weight,
    })
}

#[cfg(test)]
mod test {
    use crate::structures::{Decreasing, Parallel, Serial};
    use crate::total_order::stochastic_dominance::censored::nonrecursive::{
        algorithm, algorithm_single,
    };

    /// All-observed data reduces every cell's weighted K-M to 1 − (cell weight at or
    /// below t)/(cell weight) — the classical uncensored IDR. With w = [1, 3]:
    /// t=1: S₀₀=1, S₁₁=0, S₀₁=1/4 → fits (1/4, 1/4) → CDF row [3/4, 3/4]; t=2: [1, 1].
    #[test]
    fn test_all_observed_weighted() {
        let ((n_covariate, n_threshold), cdf) =
            algorithm(&[1.0, 2.0], &[2.0, 1.0], &[true, true], &[1.0, 3.0]).unwrap();
        assert_eq!((n_covariate, n_threshold), (2, 2));
        assert_eq!(cdf, vec![0.75, 0.75, 1.0, 1.0]);
    }

    /// Generic (non-binary-friendly) f64 weights: the running at-risk sums are
    /// maintained by repeated subtraction and can drift a few ulps below the last
    /// event's weight, so the final Kaplan-Meier factor must be treated as exactly 0,
    /// never negative. All-observed data then fits the ordinary IDR step CDFs.
    #[test]
    fn test_all_observed_generic_weights() {
        let ((n_covariate, n_threshold), cdf) = algorithm(
            &[0.0, 1.0],
            &[1.0, 2.0],
            &[true, true],
            &[1.6463212473246904, 1.4322194835320843],
        )
        .unwrap();
        assert_eq!((n_covariate, n_threshold), (2, 2));
        assert_eq!(cdf, vec![1.0, 0.0, 1.0, 1.0]);
    }

    /// Same drift tolerance for the single-threshold variant, where the cell weight
    /// comes from a cumulative-sum difference: censored mass beyond the threshold
    /// leaves the max-min over interval Kaplan-Meier survivals at the event's share
    /// of the total weight.
    #[test]
    fn test_single_generic_weights() {
        let w = [1.6293038471250594, 1.9665908508711913];
        let expected = w[1] / (w[0] + w[1]);
        let cdf = algorithm_single::<Decreasing, Serial>(
            1.5,
            &[0.0, 1.0],
            &[2.0, 1.0],
            &[false, true],
            &w,
        )
        .unwrap();
        assert_eq!(cdf.len(), 2);
        for v in cdf {
            assert!((v - expected).abs() < 1e-9, "expected {expected}, got {v}");
        }
    }

    /// Tied covariates share one output value.
    #[test]
    fn test_single_tied_covariates() {
        let run = |threshold, x: &[f64], y: &[f64], observed: &[bool]| {
            let weight = vec![1.0; x.len()];
            let serial = algorithm_single::<Decreasing, Serial>(threshold, x, y, observed, &weight);
            let parallel =
                algorithm_single::<Decreasing, Parallel>(threshold, x, y, observed, &weight);
            assert_eq!(serial.as_ref().unwrap(), &parallel.unwrap());
            serial.unwrap()
        };
        let assert_close = |cdf: Vec<f64>, expected: [f64; 2]| {
            assert_eq!(cdf.len(), expected.len());
            for (c, e) in cdf.iter().zip(expected) {
                assert!((c - e).abs() < 1e-12, "{cdf:?} vs {expected:?}");
            }
        };
        assert_close(
            run(3.5, &[1.0, 1.0, 2.0], &[1.0, 2.0, 3.0], &[true; 3]),
            [1.0, 1.0],
        );
        // Nothing of the last covariate lies at or below the threshold.
        assert_close(
            run(
                2.5,
                &[1.0, 1.0, 1.0, 2.0],
                &[2.0, 1.0, 4.0, 3.0],
                &[true; 4],
            ),
            [2.0 / 3.0, 0.0],
        );
        // Pooled over both covariates, with survival 4/5 * 2/3 * 1/2: the response censored
        // at 2.0 leaves the risk set before the event at 3.0.
        assert_close(
            run(
                4.0,
                &[1.0, 1.0, 1.0, 1.0, 2.0],
                &[1.0, 2.0, 3.0, 5.0, 4.0],
                &[true, false, true, true, true],
            ),
            [11.0 / 15.0, 11.0 / 15.0],
        );
    }

    /// -0.0 and 0.0 are the same response: the observation censored at -0.0 is still at
    /// risk at the event at 0.0.
    #[test]
    fn test_single_signed_zeros_are_tied() {
        for censored in [0.0, -0.0] {
            for x in [[1.0, 1.0], [1.0, 2.0], [2.0, 1.0]] {
                let cdf = algorithm_single::<Decreasing, Serial>(
                    0.0,
                    &x,
                    &[censored, 0.0],
                    &[false, true],
                    &[1.0; 2],
                )
                .unwrap();
                let expected = match x {
                    [1.0, 1.0] => vec![0.5],
                    [1.0, 2.0] => vec![0.5, 0.5],
                    _ => vec![1.0, 0.0],
                };
                assert_eq!(cdf, expected, "x = {x:?}, censored at {censored:?}");
            }
        }
    }

    #[test]
    fn test_single() {
        assert_eq!(
            algorithm_single::<Decreasing, Serial>(
                3.5,
                &[1.0, 2.0, 3.0, 4.0],
                &[2.0, 1.0, 4.0, 3.0],
                &[false, true, true, true],
                &[1.0; 4],
            )
            .unwrap(),
            vec![5.0 / 8.0, 5.0 / 8.0, 0.5, 0.5],
        );
    }
}
