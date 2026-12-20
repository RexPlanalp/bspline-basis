use std::cmp::{max, min};

use crate::BSplineScalar;

pub(crate) fn integrate<S, F>(
    i: usize,
    j: usize,
    knots: &[S],
    degree: usize,
    roots: &[f64],
    weights: &[f64],
    integrand: F,
) -> S
where
    S: BSplineScalar,
    F: Fn(usize, usize, S, &[S], usize) -> S,
{
    let mut result = S::zero();

    let half = <S as From<f64>>::from(0.5);

    let (lower, upper) = (max(i, j), min(i, j) + degree);

    for k in lower..=upper {
        let (span_start, span_end) = (knots[k], knots[k + 1]);

        if span_start == span_end {
            continue;
        }

        let half_b_minus_a = half * (span_end - span_start);
        let half_b_plus_a = half * (span_end + span_start);

        for (root, weight) in roots.iter().zip(weights.iter()) {
            let root = <S as From<f64>>::from(*root);
            let weight = <S as From<f64>>::from(*weight) * half_b_minus_a;

            let position = half_b_minus_a * root + half_b_plus_a;

            result = result + weight * integrand(i, j, position, knots, degree);
        }
    }

    result
}

pub(crate) fn kinetic_integrand<S>(i: usize, j: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    <S as From<f64>>::from(0.5)
        * crate::core::evaluation::db(i, x, knots, degree)
        * crate::core::evaluation::db(j, x, knots, degree)
}

pub(crate) fn potential_integrand<S, V>(potential: V) -> impl Fn(usize, usize, S, &[S], usize) -> S
where
    S: BSplineScalar,
    V: Fn(S) -> S,
{
    move |i, j, x, knots, degree| {
        crate::core::evaluation::b(i, x, knots, degree)
            * potential(x)
            * crate::core::evaluation::b(j, x, knots, degree)
    }
}

pub(crate) fn overlap_integrand<S>(i: usize, j: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    crate::core::evaluation::b(i, x, knots, degree)
        * crate::core::evaluation::b(j, x, knots, degree)
}

#[cfg(test)]
mod tests {
    use super::integrate;
    use crate::core::evaluation::{b, db};
    use crate::quadrature::GaussLegendre;
    use approx::assert_abs_diff_eq;
    use num_complex::Complex64;

    const EPSILON: f64 = 1e-12;

    #[test]
    fn every_quadrature_rule_integrates_polynomials_through_its_exact_degree() {
        let knots = [-1.0, 1.0];
        for n in 1..=16 {
            let quadrature = GaussLegendre::new(n).unwrap();
            let (roots, weights) = (quadrature.roots(), quadrature.weights());
            assert_eq!(roots.len(), n);
            assert_eq!(weights.len(), n);
            assert!(roots.iter().all(|r| r.abs() < 1.0));
            assert!(weights.iter().all(|&w| w > 0.0));
            for power in 0..2 * n {
                let actual = integrate(0, 0, &knots, 0, roots, weights, |_, _, x, _, _| {
                    x.powi(i32::try_from(power).unwrap())
                });
                let expected = if power % 2 == 0 {
                    2.0 / (power + 1) as f64
                } else {
                    0.0
                };
                assert_abs_diff_eq!(actual, expected, epsilon = EPSILON);
            }
        }
    }

    #[test]
    fn maps_quadrature_to_nonuniform_spans_and_forwards_arguments() {
        let knots = [-2.0, -1.5, 0.25, 2.0, 4.0, 7.0];
        let quadrature = GaussLegendre::new(2).unwrap();
        let (roots, weights) = (quadrature.roots(), quadrature.weights());
        // Supports of indices 1 and 2 at degree 2 overlap on [0.25, 4].
        for (i, j) in [(1, 2), (2, 1)] {
            let actual = integrate(
                i,
                j,
                &knots,
                2,
                roots,
                weights,
                |a, b, x, passed_knots, degree| {
                    assert_eq!((a, b, degree), (i, j, 2));
                    assert!(std::ptr::eq(passed_knots, knots.as_slice()));
                    assert!(x > 0.25 && x < 4.0);
                    x * x
                },
            );
            assert_abs_diff_eq!(
                actual,
                (4.0_f64.powi(3) - 0.25_f64.powi(3)) / 3.0,
                epsilon = EPSILON
            );
        }
    }

    #[test]
    fn disjoint_support_does_not_evaluate_integrand() {
        let knots = [0.0, 1.0, 2.0, 3.0, 4.0];
        let quadrature = GaussLegendre::new(1).unwrap();
        let (roots, weights) = (quadrature.roots(), quadrature.weights());
        for (i, j) in [(0, 2), (2, 0)] {
            let actual = integrate(i, j, &knots, 1, roots, weights, |_, _, _, _, _| {
                panic!("disjoint supports must not evaluate the integrand")
            });
            assert_abs_diff_eq!(actual, 0.0, epsilon = EPSILON);
        }
    }

    #[test]
    fn skips_repeated_knots_including_zero_width_overlap() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let quadrature = GaussLegendre::new(1).unwrap();
        let (roots, weights) = (quadrature.roots(), quadrature.weights());
        let actual = integrate(0, 0, &knots, 2, roots, weights, |_, _, x, _, _| {
            assert!(x > 0.0 && x < 1.0);
            1.0
        });
        assert_abs_diff_eq!(actual, 1.0, epsilon = EPSILON);

        let collapsed = [0.5; 6];
        let actual = integrate(0, 1, &collapsed, 2, roots, weights, |_, _, _, _, _| {
            panic!("zero-width spans must be skipped")
        });
        assert_abs_diff_eq!(actual, 0.0, epsilon = EPSILON);
    }

    #[test]
    fn linear_basis_mass_and_stiffness_match_analytic_matrices() {
        let knots = [0.0, 0.0, 2.0, 2.0];
        let quadrature = GaussLegendre::new(2).unwrap();
        let (roots, weights) = (quadrature.roots(), quadrature.weights());
        let mass = [[2.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0]];
        let stiffness = [[0.5, -0.5], [-0.5, 0.5]];
        for i in 0..2 {
            for j in 0..2 {
                let m = integrate(i, j, &knots, 1, roots, weights, |i, j, x, knots, degree| {
                    b(i, x, knots, degree) * b(j, x, knots, degree)
                });
                let k = integrate(i, j, &knots, 1, roots, weights, |i, j, x, knots, degree| {
                    db(i, x, knots, degree) * db(j, x, knots, degree)
                });
                assert_abs_diff_eq!(m, mass[i][j], epsilon = EPSILON);
                assert_abs_diff_eq!(k, stiffness[i][j], epsilon = EPSILON);
            }
        }
    }

    #[test]
    fn complex_contour_integrals_include_complex_measure() {
        // A piecewise contour with a bend, not a single global affine mapping.
        let knots = [
            Complex64::new(0.0, 0.0),
            Complex64::new(1.0, 0.0),
            Complex64::new(2.0, 1.0),
            Complex64::new(3.0, 2.0),
        ];
        let quadrature = GaussLegendre::new(2).unwrap();
        let (roots, weights) = (quadrature.roots(), quadrature.weights());
        let constant = integrate(0, 0, &knots, 2, roots, weights, |_, _, _, _, _| {
            Complex64::new(1.0, 0.0)
        });
        assert!((constant - (knots[3] - knots[0])).norm() < EPSILON);
        let quadratic = integrate(0, 0, &knots, 2, roots, weights, |_, _, z, _, _| z * z);
        let expected = (knots[3].powu(3) - knots[0].powu(3)) / 3.0;
        assert!((quadratic - expected).norm() < EPSILON);
    }

    #[test]
    fn complex_linear_mass_uses_bilinear_product() {
        let start = Complex64::new(0.5, -0.25);
        let length = Complex64::new(2.0, 1.0);
        let knots = [start, start, start + length, start + length];
        let quadrature = GaussLegendre::new(2).unwrap();
        let (roots, weights) = (quadrature.roots(), quadrature.weights());
        for i in 0..2 {
            for j in 0..2 {
                let actual =
                    integrate(i, j, &knots, 1, roots, weights, |i, j, z, knots, degree| {
                        b(i, z, knots, degree) * b(j, z, knots, degree)
                    });
                let expected = length / if i == j { 3.0 } else { 6.0 };
                assert!((actual - expected).norm() < EPSILON);
            }
        }
    }
}
