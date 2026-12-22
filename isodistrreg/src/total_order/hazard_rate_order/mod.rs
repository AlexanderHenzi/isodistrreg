mod censored;
mod routines;
mod uncensored;

pub use crate::total_order::preprocessing::preprocess_censored;
pub use censored::algorithm as censored;
pub use uncensored::algorithm as uncensored;

// Re-export the shared uncensored preprocessor used by the hazard-rate uncensored algorithm so
// callers can build an `AlgorithmContext` to pass into `uncensored`.
pub use crate::total_order::preprocessing::preprocess_uncensored;

#[cfg(test)]
mod test {
    use crate::structures::Increasing;
    use crate::total_order::hazard_rate_order::{
        censored, preprocess_censored, preprocess_uncensored, uncensored,
    };

    fn fit_both(x: &[f64], y: &[f64], weight: &[f64]) -> [Vec<f32>; 2] {
        let context = preprocess_uncensored(x, y, weight);
        let observed = vec![true; x.len()];
        let censored_context = preprocess_censored(x, y, &observed, weight).unwrap();
        [
            uncensored::<Increasing, _, _>(&context, &crate::NoProgress),
            censored::<Increasing, _, _>(&censored_context, &crate::NoProgress),
        ]
    }

    /// While the groups to its right die one after another, the survival of the only
    /// group left on the low end falls doubly exponentially (1/2, 1/6, 1/42, 1/1806, ...)
    /// and leaves the f32 range long before the group's last observation.
    #[test]
    fn test_vanishing_survival() {
        for n in 3..=14 {
            let x: Vec<_> = (0..n).map(|i| i as f64).collect();
            let mut y = x.clone();
            y[0] = n as f64;

            let mut expected = Vec::with_capacity(n * n);
            let mut survival = vec![1.0f64; n];
            for dying in 1..n {
                // All groups up to the dying one pool; only the lowest is still alive
                let squares: f64 = survival[..=dying].iter().map(|s| s * s).sum();
                let ratio = survival[0] / squares;
                survival[..=dying].iter_mut().for_each(|s| *s *= ratio);
                expected.extend(survival.iter().map(|s| 1.0 - s));
            }
            expected.extend(vec![1.0; n]);

            for cdfs in fit_both(&x, &y, &vec![1.0; n]) {
                assert_eq!(cdfs.len(), expected.len());
                for (&value, &expected) in cdfs.iter().zip(&expected) {
                    assert!(
                        (f64::from(value) - expected).abs() < 1e-6,
                        "n = {n}: {value} instead of {expected}",
                    );
                }
            }
        }
    }

    #[test]
    fn test_vanishing_survival_weighted() {
        let x = [5.0, 0.0, 4.0, 1.0, 6.0, 3.0, 2.0];
        let y = [4.0, 6.0, 3.0, 0.0, 5.0, 2.0, 1.0];
        let weight = [18.306, 0.135, 0.097, 19.428, 3.184, 1.376, 0.082];
        for cdfs in fit_both(&x, &y, &weight) {
            assert!(cdfs.iter().all(|v| (0.0..=1.0).contains(v)));
            assert_eq!(cdfs[cdfs.len() - 7..], [1.0; 7]);
        }

        let x: Vec<_> = (0..9).map(f64::from).collect();
        let y = [9.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
        let observed = [true, true, true, true, true, false, true, true, true];
        let weight = [2.6, 1.3, 9.6, 8.4, 6.2, 0.5, 7.9, 2.7, 6.0];
        let context = preprocess_censored(&x, &y, &observed, &weight).unwrap();
        let cdfs = censored::<Increasing, _, _>(&context, &crate::NoProgress);
        assert!(cdfs.iter().all(|v| (0.0..=1.0).contains(v)));
        assert_eq!(cdfs[cdfs.len() - 9..], [1.0; 9]);
    }
}
