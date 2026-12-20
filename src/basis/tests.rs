use super::BSplineBasis;
use crate::knot_vector::KnotVectorSpacing;
use crate::quadrature::GaussLegendre;
use crate::{Identity, KnotVector, SharpEcs, Transformation};
use approx::assert_abs_diff_eq;
use num_complex::Complex64;
use std::f64::consts::FRAC_PI_4;

const EPSILON: f64 = 1e-12;

fn basis<T: Transformation>(n_basis: usize, order: usize, transform: T) -> BSplineBasis<T> {
    let knots = KnotVector::builder()
        .start(0.0)
        .end(2.0)
        .n_knots(n_basis + order)
        .multiplicity(order)
        .spacing(KnotVectorSpacing::Linear)
        .transform(transform)
        .build()
        .unwrap();
    BSplineBasis::new(n_basis, order, knots).unwrap()
}

#[test]
fn overlap_matches_linear_mass_matrix() {
    let quadrature = GaussLegendre::new(2).unwrap();
    let basis = basis(2, 2, Identity::new());
    let expected = [[2.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0]];
    for (i, row) in expected.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            assert_abs_diff_eq!(
                basis.integrate_overlap(i, j, &quadrature),
                value,
                epsilon = EPSILON
            );
        }
    }
}

#[test]
fn kinetic_includes_one_half_factor() {
    let quadrature = GaussLegendre::new(2).unwrap();
    let basis = basis(2, 2, Identity::new());
    let expected = [[0.25, -0.25], [-0.25, 0.25]];
    for (i, row) in expected.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            assert_abs_diff_eq!(
                basis.integrate_kinetic(i, j, &quadrature),
                value,
                epsilon = EPSILON
            );
        }
    }
}

#[test]
fn potential_matches_position_weighted_mass_matrix() {
    let quadrature = GaussLegendre::new(2).unwrap();
    let basis = basis(2, 2, Identity::new());
    let expected = [[1.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 1.0]];
    // Capturing a coefficient also checks that the API accepts closures.
    let coefficient = 3.0;
    for (i, row) in expected.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            let actual = basis.integrate_potential(i, j, |x| coefficient * x, &quadrature);
            assert_abs_diff_eq!(actual, coefficient * value, epsilon = EPSILON);
        }
    }
}

#[test]
fn degree_zero_accepts_precomputed_and_generated_rules() {
    let basis = basis(1, 1, Identity::new());
    for order in [1, 16, 17, 32] {
        let quadrature = GaussLegendre::new(order).unwrap();
        assert_abs_diff_eq!(
            basis.integrate_overlap(0, 0, &quadrature),
            2.0,
            epsilon = EPSILON
        );
        assert_abs_diff_eq!(
            basis.integrate_kinetic(0, 0, &quadrature),
            0.0,
            epsilon = EPSILON
        );
        assert_abs_diff_eq!(
            basis.integrate_potential(0, 0, |_| 3.0, &quadrature),
            6.0,
            epsilon = EPSILON
        );
    }
}

#[test]
fn disjoint_basis_functions_have_zero_matrix_elements() {
    let quadrature = GaussLegendre::new(2).unwrap();
    let basis = basis(4, 2, Identity::new());
    for (i, j) in [(0, 3), (3, 0)] {
        assert_abs_diff_eq!(
            basis.integrate_overlap(i, j, &quadrature),
            0.0,
            epsilon = EPSILON
        );
        assert_abs_diff_eq!(
            basis.integrate_kinetic(i, j, &quadrature),
            0.0,
            epsilon = EPSILON
        );
        let potential = basis.integrate_potential(
            i,
            j,
            |_| panic!("disjoint supports must skip potential evaluation"),
            &quadrature,
        );
        assert_abs_diff_eq!(potential, 0.0, epsilon = EPSILON);
    }
}

#[test]
fn sharp_ecs_integrates_with_transformed_coordinates_and_measure() {
    let quadrature = GaussLegendre::new(2).unwrap();
    // Put the cutoff at the left endpoint so the entire interval is rotated.
    let basis = basis(2, 2, SharpEcs::new(0.0, FRAC_PI_4).unwrap());
    let length = Complex64::from_polar(2.0, FRAC_PI_4);
    for i in 0..2 {
        for j in 0..2 {
            let overlap = basis.integrate_overlap(i, j, &quadrature);
            let expected_overlap = length / if i == j { 3.0 } else { 6.0 };
            assert!((overlap - expected_overlap).norm() < EPSILON);

            let kinetic = basis.integrate_kinetic(i, j, &quadrature);
            let expected_kinetic = (if i == j { 0.5 } else { -0.5 }) / length;
            assert!((kinetic - expected_kinetic).norm() < EPSILON);

            let potential = basis.integrate_potential(i, j, |z| z, &quadrature);
            let denominator = if i == 1 && j == 1 { 4.0 } else { 12.0 };
            assert!((potential - length * length / denominator).norm() < EPSILON);
        }
    }
}
