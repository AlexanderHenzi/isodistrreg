//! Progress is reported once per threshold, whichever shortcut a fit takes, so that a
//! progress bar is complete when the fit is.

use isodistrreg::{Increasing, ProgressTracker, StochasticOrder, total_order};
use std::sync::atomic::{AtomicUsize, Ordering};

#[derive(Default)]
struct Counter {
    total: AtomicUsize,
    completed: AtomicUsize,
}

impl ProgressTracker for Counter {
    fn set_total(&self, total: usize) {
        self.total.store(total, Ordering::Relaxed);
    }

    fn increment(&self) {
        self.completed.fetch_add(1, Ordering::Relaxed);
    }

    fn finish(&self) {}
}

impl Counter {
    fn assert_completed(&self, expected_total: usize, label: &str) {
        let read = |count: &AtomicUsize| count.load(Ordering::Relaxed);
        assert_eq!(
            (read(&self.completed), read(&self.total)),
            (expected_total, expected_total),
            "{label}: completed steps and total",
        );
    }
}

const ORDERS: [StochasticOrder; 2] = [
    StochasticOrder::StochasticDominance,
    StochasticOrder::HazardRateOrder,
];

/// `(label, x, y, observed)`: one covariate, one threshold, one observation, everything
/// censored, and data without a shortcut.
type Case = (&'static str, [f64; 5], [f64; 5], Option<&'static [bool; 5]>);
const CASES: [Case; 8] = [
    ("one covariate", [1.0; 5], [3.0, 1.0, 2.0, 5.0, 4.0], None),
    (
        "one covariate, censored",
        [1.0; 5],
        [3.0, 1.0, 2.0, 5.0, 4.0],
        Some(&[true, true, false, true, true]),
    ),
    ("one threshold", [1.0, 2.0, 3.0, 4.0, 5.0], [1.0; 5], None),
    (
        "one threshold, censored",
        [1.0, 2.0, 3.0, 4.0, 5.0],
        [1.0, 1.0, 1.0, 1.0, 2.0],
        Some(&[true, true, false, true, false]),
    ),
    ("one point", [1.0; 5], [1.0; 5], None),
    (
        "all censored",
        [1.0, 2.0, 3.0, 4.0, 5.0],
        [3.0, 1.0, 2.0, 5.0, 4.0],
        Some(&[false; 5]),
    ),
    (
        "regular",
        [1.0, 2.0, 3.0, 4.0, 5.0],
        [3.0, 1.0, 2.0, 5.0, 4.0],
        None,
    ),
    (
        "regular, censored",
        [1.0, 2.0, 3.0, 4.0, 5.0],
        [3.0, 1.0, 2.0, 5.0, 4.0],
        Some(&[true, true, false, true, true]),
    ),
];

#[test]
fn total_order_reports_every_threshold() {
    use isodistrreg::IsotonicDistributionalRegressionFit as _;

    for (label, x, y, observed) in CASES {
        for order in ORDERS {
            for decreasing in [false, true] {
                let counter = Counter::default();
                let fit = total_order::Fit::<f64, f64>::fit::<f64>(
                    &x,
                    &y,
                    observed.map(|o| o.as_slice()),
                    None,
                    Increasing,
                    order,
                    decreasing,
                    total_order::Config,
                    &counter,
                )
                .unwrap();
                counter.assert_completed(fit.thresholds.len(), label);
            }
        }
    }
}

#[cfg(feature = "partial-order")]
#[test]
fn partial_order_reports_every_threshold() {
    use isodistrreg::IsotonicDistributionalRegressionFit as _;
    use isodistrreg::partial_order::{CovariateGroups, Fit};

    for (label, x, y, observed) in CASES {
        for order in ORDERS {
            if observed.is_some() && matches!(order, StochasticOrder::HazardRateOrder) {
                continue; // not supported
            }
            let counter = Counter::default();
            let fit = Fit::<f64, f64>::fit::<f64>(
                &x.iter().flat_map(|&x| [x, x]).collect::<Vec<_>>(),
                &y,
                observed.map(|o| o.as_slice()),
                None,
                CovariateGroups::empty(2),
                order,
                false,
                Default::default(),
                &counter,
            )
            .unwrap();
            counter.assert_completed(fit.thresholds.len(), label);
        }
    }
}

#[cfg(feature = "subagging")]
#[test]
fn subagging_reports_every_step() {
    use isodistrreg::IsotonicDistributionalRegressionFit as _;
    use isodistrreg::subagging::{Config, Fit};

    for (label, x, y, observed) in CASES {
        for order in ORDERS {
            for config in [
                || Config::disable(5),
                || Config::new(4, 5, false, None, 1),
                || Config::new(7, 2, false, Some(1), 1),
                || Config::new(7, 5, true, Some(1), 1),
            ] {
                let counter = Counter::default();
                Fit::<total_order::Fit<f64, f64>>::fit::<f64>(
                    &x,
                    &y,
                    observed.map(|o| o.as_slice()),
                    None,
                    Increasing,
                    order,
                    false,
                    (config(), total_order::Config),
                    &counter,
                )
                .unwrap();
                counter.assert_completed(100, label);
            }
        }
    }
}
