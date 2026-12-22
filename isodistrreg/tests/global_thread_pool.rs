//! No fit may start rayon's global thread pool. Its worker threads do not survive a `fork`,
//! but the child process inherits the pool as initialized, so the same call in a child
//! (`parallel::mclapply` in R) would wait forever.
//!
//! The global pool belongs to the process, so this file holds a single test.
#![cfg(feature = "parallel")]

use isodistrreg::Parallel;
use isodistrreg::total_order::stochastic_dominance::{
    censored_nonrecursive, censored_nonrecursive_single,
};

#[test]
fn global_pool_is_not_started() {
    let x = [1.0, 2.0, 3.0, 4.0];
    let y = [2.0, 1.0, 4.0, 3.0];
    let observed = [false, true, false, true];
    let weight = [1.0, 2.0, 1.0, 1.0];

    let ((n_covariate, n_threshold), _) =
        censored_nonrecursive(&x, &y, &observed, &weight).unwrap();
    assert_eq!((n_covariate, n_threshold), (4, 4));
    let cdf = censored_nonrecursive_single::<isodistrreg::Decreasing, Parallel>(
        2.5, &x, &y, &observed, &weight,
    )
    .unwrap();
    assert_eq!(cdf.len(), 4);

    // Fails if the pool already exists.
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build_global()
        .expect("the global thread pool was started");
}
