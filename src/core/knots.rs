use std::f64::consts::FRAC_PI_2;

/// Generates a uniformly spaced sequence.
pub(crate) fn linear_sequence(start: f64, end: f64, n_points: usize) -> Vec<f64> {
    assert!(start.is_finite() && end.is_finite());
    assert!(start < end);
    assert!(n_points >= 2);

    let step_size = (end - start) / (n_points - 1) as f64;

    (1..=n_points)
        .map(|i| start + step_size * (i - 1) as f64)
        .collect()
}

/// Generates an exponentially spaced sequence.
///
/// A zero value of `gamma` produces a linear sequence.
pub(crate) fn exponential_sequence(start: f64, end: f64, n_points: usize, gamma: f64) -> Vec<f64> {
    assert!(start.is_finite() && end.is_finite());
    assert!(start < end);
    assert!(n_points >= 2);
    assert!(gamma.is_finite());

    if gamma == 0.0 {
        return linear_sequence(start, end, n_points);
    }

    let intervals = (n_points - 1) as f64;
    let denominator = gamma.exp_m1();
    let length = end - start;

    assert!(denominator.is_finite());

    (1..=n_points)
        .map(|i| {
            let t = (i - 1) as f64 / intervals;
            start + length * ((gamma * t).exp_m1() / denominator)
        })
        .collect()
}

/// Generates a sequence with sinusoidally distributed points.
pub(crate) fn sineline_sequence(start: f64, end: f64, n_points: usize, alpha: f64) -> Vec<f64> {
    assert!(start.is_finite() && end.is_finite());
    assert!(start < end);
    assert!(n_points >= 2);
    assert!(alpha.is_finite() && alpha > 0.0);

    let length = end - start;
    let intervals = (n_points - 1) as f64;

    (1..=n_points)
        .map(|i| {
            let t = (i - 1) as f64 / intervals;
            start + length * (FRAC_PI_2 * t.powf(alpha)).sin()
        })
        .collect()
}

/// Generates a sequence with parabolic spacing near the start
/// and linear spacing beyond the transition coordinate.
///
/// The transition index is rounded down and the transition
/// coordinate is recalculated to preserve first-derivative
/// continuity.
pub(crate) fn linear_parabolic_sequence(
    start: f64,
    end: f64,
    n_points: usize,
    r0: f64,
) -> Vec<f64> {
    assert!(start.is_finite() && end.is_finite());
    assert!(start < end);
    assert!(n_points >= 3);
    assert!(r0.is_finite() && start < r0 && r0 < end);

    let length = end - start;
    let distance = r0 - start;

    // Calculate the fractional transition index.
    let i0 = 1.0 + 2.0 * distance * (n_points - 1) as f64 / (length + distance);

    // Round down to a valid interior index.
    let i0 = (i0.floor() as usize).clamp(2, n_points - 1);

    let m = (i0 - 1) as f64;
    let k = (n_points - i0) as f64;

    // Recalculate the transition coordinate to preserve
    // first-derivative continuity.
    let r0 = start + length * m / (m + 2.0 * k);

    let alpha = (r0 - start) / m.powi(2);
    let beta = (end - r0) / k;

    (1..=n_points)
        .map(|i| {
            if i < i0 {
                start + alpha * ((i - 1) as f64).powi(2)
            } else {
                r0 + beta * (i - i0) as f64
            }
        })
        .collect()
}

pub(crate) fn snap_to_nearest(knots: &[f64], r0: f64) -> f64 {
    knots
        .iter()
        .copied()
        .min_by(|a, b| (a - r0).abs().total_cmp(&(b - r0).abs()))
        .expect("Knot sequence must not be empty")
}
