use std::f64::consts::FRAC_PI_2;

#[cfg_attr(not(test), expect(dead_code))]
pub(crate) fn linear_sequence(start: f64, end: f64, n_points: usize) -> Vec<f64> {
    assert!(start.is_finite() && end.is_finite());
    assert!(start < end);
    assert!(n_points >= 2);

    let step_size = (end - start) / (n_points - 1) as f64;

    (1..=n_points)
        .map(|i| start + step_size * (i - 1) as f64)
        .collect()
}

#[cfg_attr(not(test), expect(dead_code))]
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

#[cfg_attr(not(test), expect(dead_code))]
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

#[cfg_attr(not(test), expect(dead_code))]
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

    let i0 = 1.0 + 2.0 * distance * (n_points - 1) as f64 / (length + distance);

    let i0 = (i0.floor() as usize).clamp(2, n_points - 1);

    let m = (i0 - 1) as f64;
    let k = (n_points - i0) as f64;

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

#[cfg_attr(not(test), expect(dead_code))]
pub(crate) fn snap_to_nearest(sequence: &[f64], r0: f64) -> f64 {
    sequence
        .iter()
        .copied()
        .min_by(|a, b| (a - r0).abs().total_cmp(&(b - r0).abs()))
        .expect("Knot sequence must not be empty")
}

#[cfg_attr(not(test), expect(dead_code))]
pub(crate) fn apply_multiplicity(sequence: &[f64], multiplicity: usize) -> Vec<f64> {
    assert!(!sequence.is_empty());
    assert!(multiplicity >= 1);

    let first = *sequence.first().unwrap();
    let last = *sequence.last().unwrap();

    std::iter::repeat_n(first, multiplicity - 1)
        .chain(sequence.iter().copied())
        .chain(std::iter::repeat_n(last, multiplicity - 1))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    use approx::assert_relative_eq;

    fn assert_sequence(actual: &[f64], expected: &[f64]) {
        assert_relative_eq!(actual, expected, epsilon = 1e-12, max_relative = 1e-12);
    }

    #[test]
    fn linear_spacing_and_minimum_size() {
        assert_sequence(&linear_sequence(-2.0, 4.0, 5), &[-2.0, -0.5, 1.0, 2.5, 4.0]);
        assert_sequence(&linear_sequence(-2.0, 4.0, 2), &[-2.0, 4.0]);
    }

    #[test]
    fn exponential_zero_gamma_is_linear() {
        assert_sequence(
            &exponential_sequence(-2.0, 4.0, 5, 0.0),
            &[-2.0, -0.5, 1.0, 2.5, 4.0],
        );
    }

    #[test]
    fn exponential_positive_and_negative_gamma() {
        let gamma = 4.0_f64.ln();
        assert_sequence(&exponential_sequence(2.0, 8.0, 3, gamma), &[2.0, 4.0, 8.0]);
        assert_sequence(&exponential_sequence(2.0, 8.0, 3, -gamma), &[2.0, 6.0, 8.0]);
        assert_sequence(&exponential_sequence(2.0, 8.0, 2, gamma), &[2.0, 8.0]);
    }

    #[test]
    fn exponential_small_gamma_stays_close_to_linear() {
        assert_sequence(&exponential_sequence(0.0, 1.0, 3, 1e-14), &[0.0, 0.5, 1.0]);
    }

    #[test]
    fn sineline_spacing_and_alpha() {
        assert_sequence(
            &sineline_sequence(2.0, 6.0, 3, 1.0),
            &[2.0, 2.0 + 2.0 * 2.0_f64.sqrt(), 6.0],
        );
        assert_sequence(&sineline_sequence(2.0, 6.0, 2, 1.0), &[2.0, 6.0]);
        let lower = sineline_sequence(0.0, 1.0, 5, 0.5);
        let standard = sineline_sequence(0.0, 1.0, 5, 1.0);
        let higher = sineline_sequence(0.0, 1.0, 5, 2.0);
        for i in 1..4 {
            assert!(lower[i] > standard[i]);
            assert!(standard[i] > higher[i]);
        }
    }

    #[test]
    fn linear_parabolic_spacing_and_transition() {
        assert_sequence(
            &linear_parabolic_sequence(2.0, 15.5, 7, 6.5),
            &[2.0, 2.5, 4.0, 6.5, 9.5, 12.5, 15.5],
        );
        assert_sequence(
            &linear_parabolic_sequence(0.0, 3.0, 3, 1.0),
            &[0.0, 1.0, 3.0],
        );
    }

    #[test]
    fn linear_parabolic_extreme_transitions_stay_ordered() {
        for r0 in [0.0001, 0.9999] {
            let sequence = linear_parabolic_sequence(0.0, 1.0, 8, r0);
            assert_eq!(sequence.len(), 8);
            assert_relative_eq!(sequence[0], 0.0, epsilon = 1e-12);
            assert_relative_eq!(sequence[7], 1.0, epsilon = 1e-12);
            assert!(sequence.windows(2).all(|pair| pair[0] < pair[1]));
        }
    }

    #[test]
    fn generators_reject_invalid_domains_and_counts() {
        for (start, end, count) in [
            (1.0, 1.0, 4),
            (2.0, 1.0, 4),
            (f64::NAN, 1.0, 4),
            (0.0, f64::NAN, 4),
            (f64::NEG_INFINITY, 1.0, 4),
            (0.0, f64::INFINITY, 4),
            (0.0, 1.0, 0),
            (0.0, 1.0, 1),
        ] {
            assert!(std::panic::catch_unwind(|| linear_sequence(start, end, count)).is_err());
            assert!(
                std::panic::catch_unwind(|| exponential_sequence(start, end, count, 1.0)).is_err()
            );
            assert!(
                std::panic::catch_unwind(|| sineline_sequence(start, end, count, 1.0)).is_err()
            );
            assert!(
                std::panic::catch_unwind(|| linear_parabolic_sequence(start, end, count, 0.5))
                    .is_err()
            );
        }
    }

    #[test]
    fn generators_reject_invalid_shape_parameters() {
        for gamma in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1000.0] {
            assert!(std::panic::catch_unwind(|| exponential_sequence(0.0, 1.0, 4, gamma)).is_err());
        }
        for alpha in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(std::panic::catch_unwind(|| sineline_sequence(0.0, 1.0, 4, alpha)).is_err());
        }
        for r0 in [
            0.0,
            1.0,
            -1.0,
            2.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            assert!(
                std::panic::catch_unwind(|| linear_parabolic_sequence(0.0, 1.0, 4, r0)).is_err()
            );
        }
        assert!(std::panic::catch_unwind(|| linear_parabolic_sequence(0.0, 1.0, 2, 0.5)).is_err());
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "Snapping must return an existing value exactly."
    )]
    fn snap_selects_nearest_point_and_handles_boundaries() {
        let sequence = [1.0, 3.0, 8.0];
        for (target, expected) in [(-5.0, 1.0), (3.0, 3.0), (4.0, 3.0), (7.0, 8.0), (20.0, 8.0)] {
            assert_eq!(snap_to_nearest(&sequence, target), expected);
        }
        assert_eq!(snap_to_nearest(&[4.0], 100.0), 4.0);
    }

    #[test]
    #[should_panic(expected = "Knot sequence must not be empty")]
    fn snap_rejects_empty_sequence() {
        snap_to_nearest(&[], 0.0);
    }

    #[test]
    fn multiplicity_repeats_only_endpoints() {
        assert_eq!(
            &apply_multiplicity(&[1.0, 2.0, 4.0], 3),
            &[1.0, 1.0, 1.0, 2.0, 4.0, 4.0, 4.0],
        );
        assert_eq!(&apply_multiplicity(&[1.0, 2.0, 4.0], 1), &[1.0, 2.0, 4.0]);
        assert_eq!(&apply_multiplicity(&[2.0], 2), &[2.0, 2.0, 2.0]);
    }

    #[test]
    #[should_panic(expected = "assertion failed: !sequence.is_empty()")]
    fn multiplicity_rejects_empty_sequence() {
        apply_multiplicity(&[], 2);
    }

    #[test]
    #[should_panic(expected = "assertion failed: multiplicity >= 1")]
    fn multiplicity_rejects_zero() {
        apply_multiplicity(&[1.0, 2.0], 0);
    }
}
