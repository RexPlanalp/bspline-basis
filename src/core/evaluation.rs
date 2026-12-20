use crate::BSplineScalar;
use crate::core::scalar::scalar;

fn weighted_term<S: BSplineScalar>(numerator: S, denominator: S, value: S) -> S {
    if denominator == S::zero() {
        S::zero()
    } else {
        numerator / denominator * value
    }
}

fn combine<S: BSplineScalar>(
    i: usize,
    knots: &[S],
    degree: usize,
    values: (S, S),
    numerators: (S, S),
) -> S {
    let denom1 = knots[i + degree] - knots[i];
    let denom2 = knots[i + degree + 1] - knots[i + 1];

    weighted_term(numerators.0, denom1, values.0) + weighted_term(numerators.1, denom2, values.1)
}

fn bspline_values<S: BSplineScalar>(i: usize, x: S, knots: &[S], degree: usize) -> (S, S) {
    static MAX_DEGREE: usize = 16;

    let mut stack;
    let mut heap;
    let bspline_values = if degree > MAX_DEGREE {
        heap = vec![S::zero(); degree + 1];
        heap.as_mut_slice()
    } else {
        stack = [S::zero(); MAX_DEGREE + 1];
        &mut stack[..=degree]
    };

    for idx in 0..=degree {
        if knots[i + idx].re() <= x.re() && x.re() < knots[i + idx + 1].re() {
            bspline_values[idx] = S::one();
        }
    }

    let mut current_degree = 1;
    while current_degree < degree {
        for idx in 0..=(degree - current_degree) {
            let j = i + idx;

            bspline_values[idx] = combine(
                j,
                knots,
                current_degree,
                (bspline_values[idx], bspline_values[idx + 1]),
                (x - knots[j], knots[j + current_degree + 1] - x),
            );
        }

        current_degree += 1;
    }

    (bspline_values[0], bspline_values[1])
}

pub(crate) fn b<S: BSplineScalar>(i: usize, x: S, knots: &[S], degree: usize) -> S {
    if degree == 0 {
        if knots[i].re() <= x.re() && x.re() < knots[i + 1].re() {
            return S::one();
        }

        return S::zero();
    }

    if x.re() < knots[i].re() || knots[i + degree + 1].re() <= x.re() {
        return S::zero();
    }

    combine(
        i,
        knots,
        degree,
        bspline_values(i, x, knots, degree),
        (x - knots[i], knots[i + degree + 1] - x),
    )
}

pub(crate) fn db<S: BSplineScalar>(i: usize, x: S, knots: &[S], degree: usize) -> S {
    if degree == 0 {
        return S::zero();
    }

    if x.re() < knots[i].re() || knots[i + degree + 1].re() <= x.re() {
        return S::zero();
    }

    let degree_s = scalar::<S>(degree);

    combine(
        i,
        knots,
        degree,
        bspline_values(i, x, knots, degree),
        (degree_s, S::zero() - degree_s),
    )
}
#[cfg(test)]
mod tests {
    use super::{b, db};
    use approx::assert_abs_diff_eq;
    use num_complex::Complex64;

    const EPSILON: f64 = 1e-12;

    #[test]
    fn degree_zero_uses_half_open_intervals() {
        let knots = [0.0, 1.0, 1.0, 2.0];
        for (i, x, expected) in [
            (0, -0.1, 0.0),
            (0, 0.0, 1.0),
            (0, 0.5, 1.0),
            (0, 1.0, 0.0),
            (1, 1.0, 0.0),
            (2, 1.0, 1.0),
            (2, 2.0, 0.0),
        ] {
            assert_abs_diff_eq!(b(i, x, &knots, 0), expected, epsilon = EPSILON);
            assert_abs_diff_eq!(db(i, x, &knots, 0), 0.0, epsilon = EPSILON);
        }
    }

    #[test]
    fn linear_basis_has_expected_slopes_on_nonuniform_knots() {
        let knots = [0.0, 1.0, 3.0];
        for (x, value, derivative) in [
            (-0.5, 0.0, 0.0),
            (0.0, 0.0, 1.0),
            (0.5, 0.5, 1.0),
            (1.0, 1.0, -0.5),
            (2.0, 0.5, -0.5),
            (3.0, 0.0, 0.0),
            (4.0, 0.0, 0.0),
        ] {
            assert_abs_diff_eq!(b(0, x, &knots, 1), value, epsilon = EPSILON);
            assert_abs_diff_eq!(db(0, x, &knots, 1), derivative, epsilon = EPSILON);
        }
    }

    #[test]
    fn clamped_cubic_matches_bernstein_polynomials() {
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        for x in [0.0_f64, 0.1, 0.25, 0.5, 0.9] {
            let y = 1.0 - x;
            let values = [y.powi(3), 3.0 * x * y * y, 3.0 * x * x * y, x.powi(3)];
            let derivatives = [
                -3.0 * y * y,
                3.0 * y * y - 6.0 * x * y,
                6.0 * x * y - 3.0 * x * x,
                3.0 * x * x,
            ];
            for i in 0..4 {
                assert_abs_diff_eq!(b(i, x, &knots, 3), values[i], epsilon = EPSILON);
                assert_abs_diff_eq!(db(i, x, &knots, 3), derivatives[i], epsilon = EPSILON);
            }
        }
    }

    #[test]
    fn repeated_interior_knots_preserve_partition_of_unity() {
        let knots = [0.0, 0.0, 0.0, 0.3, 0.3, 0.7, 1.0, 1.0, 1.0];
        for x in [0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 0.999] {
            let mut sum = 0.0;
            let mut derivative_sum = 0.0;
            for i in 0..6 {
                let value = b(i, x, &knots, 2);
                assert!(value >= -EPSILON);
                sum += value;
                derivative_sum += db(i, x, &knots, 2);
            }
            assert_abs_diff_eq!(sum, 1.0, epsilon = EPSILON);
            assert_abs_diff_eq!(derivative_sum, 0.0, epsilon = EPSILON);
        }
    }

    #[test]
    fn zero_width_support_and_right_endpoint_return_zero() {
        let collapsed = [0.5; 5];
        let clamped = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        for i in 0..3 {
            assert_abs_diff_eq!(b(i, 1.0, &clamped, 2), 0.0, epsilon = EPSILON);
            assert_abs_diff_eq!(db(i, 1.0, &clamped, 2), 0.0, epsilon = EPSILON);
        }
        assert_abs_diff_eq!(b(0, 0.5, &collapsed, 3), 0.0, epsilon = EPSILON);
        assert_abs_diff_eq!(db(0, 0.5, &collapsed, 3), 0.0, epsilon = EPSILON);
    }

    #[test]
    fn derivatives_match_finite_differences_away_from_knots() {
        let knots = [0.0, 0.0, 0.0, 0.0, 0.2, 0.65, 1.0, 1.0, 1.0, 1.0];
        let h = 1e-6;
        for x in [0.1, 0.3, 0.5, 0.8, 0.95] {
            for i in 0..6 {
                let numerical = (b(i, x + h, &knots, 3) - b(i, x - h, &knots, 3)) / (2.0 * h);
                assert_abs_diff_eq!(db(i, x, &knots, 3), numerical, epsilon = 1e-8);
            }
        }
    }

    #[test]
    fn stack_limit_and_heap_path_match_bernstein_endpoint_functions() {
        for degree in [16_usize, 17] {
            let mut knots = vec![0.0; degree + 1];
            knots.extend(vec![1.0; degree + 1]);
            let p = i32::try_from(degree).unwrap();
            for x in [0.1_f64, 0.5, 0.9] {
                assert_abs_diff_eq!(
                    b(0, x, &knots, degree),
                    (1.0 - x).powi(p),
                    epsilon = EPSILON
                );
                assert_abs_diff_eq!(b(degree, x, &knots, degree), x.powi(p), epsilon = EPSILON);
                assert_abs_diff_eq!(
                    db(0, x, &knots, degree),
                    -(degree as f64) * (1.0 - x).powi(p - 1),
                    epsilon = EPSILON
                );
                assert_abs_diff_eq!(
                    db(degree, x, &knots, degree),
                    degree as f64 * x.powi(p - 1),
                    epsilon = EPSILON
                );
                let sum: f64 = (0..=degree).map(|i| b(i, x, &knots, degree)).sum();
                assert_abs_diff_eq!(sum, 1.0, epsilon = EPSILON);
            }
        }
    }

    #[test]
    fn complex_affine_knots_scale_derivatives() {
        let scale = Complex64::new(2.0, 1.0);
        let offset = Complex64::new(0.5, -0.25);
        let knots = [
            offset,
            offset,
            offset,
            offset + scale,
            offset + scale,
            offset + scale,
        ];
        for t in [0.0_f64, 0.25, 0.5, 0.9] {
            let x = offset + scale * t;
            let values = [(1.0 - t).powi(2), 2.0 * t * (1.0 - t), t * t];
            let derivatives = [-2.0 * (1.0 - t), 2.0 - 4.0 * t, 2.0 * t];
            for i in 0..3 {
                assert!((b(i, x, &knots, 2) - values[i]).norm() < EPSILON);
                assert!((db(i, x, &knots, 2) - derivatives[i] / scale).norm() < EPSILON);
            }
        }
        let outside = offset - scale;
        assert!(b(0, outside, &knots, 2).norm() < EPSILON);
        assert!(db(0, outside, &knots, 2).norm() < EPSILON);
    }
}
