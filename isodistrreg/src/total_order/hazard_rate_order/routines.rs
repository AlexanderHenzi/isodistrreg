use crate::structures::Observation;

/// Fitted survival below which a leading group counts as dead.
///
/// The CDF is exactly 1.0f32 long before. Survival can square from one threshold to the
/// next, and the ratio regressions divide by it and use its square as a weight, so it has to
/// be taken out before the square leaves the f32 range. It must not be much larger either: a
/// group with a large weight can still influence the groups next to it.
pub const NEGLIGIBLE_SURVIVAL: f32 = 1e-18;

/// For each observation the weight its covariate has left after it, and for each covariate
/// its total weight.
///
/// The weights are summed from the last observation backwards. The remaining weight is thus
/// positive as long as the covariate has observations left and exactly 0 after its last one,
/// and accurate relative to its own size. Subtracting from the total instead leaves the
/// round-off of the large sums in the small ones, which can then reach 0 early.
pub fn remaining_weights<Y, S>(
    observations: &[Observation<usize, Y, S, f32>],
    n_covariate: usize,
) -> (Vec<f32>, Vec<f32>) {
    // f64, because the rounding errors of an f32 sum add up
    let mut totals = vec![0.0_f64; n_covariate];
    let mut remaining = vec![0.0; observations.len()];
    for (remaining, observation) in remaining.iter_mut().zip(observations).rev() {
        *remaining = totals[observation.x] as f32;
        totals[observation.x] += f64::from(observation.weight);
    }
    let totals = totals.into_iter().map(|total| total as f32).collect();
    (remaining, totals)
}

#[cfg(test)]
mod test {
    use super::*;

    /// The rounding errors of many weights that take few values do not add up.
    #[test]
    fn remaining_weights_do_not_drift() {
        let n = 300_000;
        let observations: Vec<_> = (0..n)
            .map(|y| Observation {
                x: y % 2,
                y,
                observed: (),
                weight: [0.1, 0.2f32][(y * y / 7) % 2],
            })
            .collect();
        let (remaining, totals) = remaining_weights(&observations, 2);
        let mut exact = [0.0; 2];
        for (o, &remaining) in observations.iter().zip(&remaining).rev() {
            let expected: f64 = exact[o.x];
            assert!((f64::from(remaining) - expected).abs() <= 1.2e-7 * expected);
            exact[o.x] += f64::from(o.weight);
        }
        for (total, expected) in totals.into_iter().zip(exact) {
            assert!((f64::from(total) / expected - 1.0).abs() < 1.2e-7);
        }
    }
}
