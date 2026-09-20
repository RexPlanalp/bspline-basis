use super::{b, db};

use num_complex::Complex64;

const EPS: f64 = 1.0e-12;

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= EPS,
        "expected {expected:.16e}, got {actual:.16e}; |error| = {:.3e}",
        (actual - expected).abs()
    );
}

fn assert_complex_close(actual: Complex64, expected: Complex64) {
    assert!(
        (actual - expected).norm() <= EPS,
        "expected {expected:?}, got {actual:?}; |error| = {:.3e}",
        (actual - expected).norm()
    );
}

#[test]
fn degree_zero_basis_is_one_on_its_half_open_interval() {
    let knots = [0.0, 1.0, 2.0];

    assert_close(b(0, 0.0, &knots, 0), 1.0);
    assert_close(b(0, 0.5, &knots, 0), 1.0);

    assert_close(b(0, 1.0, &knots, 0), 0.0);
    assert_close(b(1, 1.0, &knots, 0), 1.0);
}

#[test]
fn degree_zero_basis_is_zero_outside_its_interval() {
    let knots = [0.0, 1.0, 2.0];

    assert_close(b(0, -0.25, &knots, 0), 0.0);
    assert_close(b(0, 1.25, &knots, 0), 0.0);
}

#[test]
fn degree_zero_derivative_is_zero() {
    let knots = [0.0, 1.0, 2.0];

    assert_close(db(0, 0.5, &knots, 0), 0.0);
    assert_close(db(1, 1.5, &knots, 0), 0.0);
}

#[test]
fn linear_basis_has_expected_hat_values() {
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];

    assert_close(b(1, 0.25, &knots, 1), 0.25);
    assert_close(b(1, 0.50, &knots, 1), 0.50);
    assert_close(b(1, 1.00, &knots, 1), 1.00);
    assert_close(b(1, 1.50, &knots, 1), 0.50);
    assert_close(b(1, 2.00, &knots, 1), 0.00);
}

#[test]
fn linear_basis_derivative_has_expected_piecewise_values() {
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];

    assert_close(db(1, 0.25, &knots, 1), 1.0);
    assert_close(db(1, 0.75, &knots, 1), 1.0);

    assert_close(db(1, 1.25, &knots, 1), -1.0);
    assert_close(db(1, 1.75, &knots, 1), -1.0);

    assert_close(db(1, 2.25, &knots, 1), 0.0);
}

#[test]
fn repeated_knots_handle_zero_denominators_correctly() {
    let knots = [0.0, 0.0, 1.0, 2.0];

    assert_close(b(0, 0.25, &knots, 1), 0.75);
    assert_close(db(0, 0.25, &knots, 1), -1.0);
}

#[test]
fn quadratic_basis_functions_form_partition_of_unity() {
    let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
    let degree = 2;
    let n_basis = knots.len() - degree - 1;

    for x in [0.1, 0.5, 1.25, 1.75, 2.5, 2.9] {
        let sum: f64 = (0..n_basis).map(|i| b(i, x, &knots, degree)).sum();

        assert_close(sum, 1.0);
    }
}

#[test]
fn quadratic_basis_derivatives_sum_to_zero() {
    let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
    let degree = 2;
    let n_basis = knots.len() - degree - 1;

    for x in [0.1, 0.5, 1.25, 1.75, 2.5, 2.9] {
        let sum: f64 = (0..n_basis).map(|i| db(i, x, &knots, degree)).sum();

        assert_close(sum, 0.0);
    }
}

#[test]
fn complex_rotation_preserves_basis_values() {
    let theta = std::f64::consts::PI / 6.0;
    let rotation = Complex64::new(theta.cos(), theta.sin());

    let real_knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];

    let knots: Vec<Complex64> = real_knots
        .into_iter()
        .map(|t| rotation * Complex64::new(t, 0.0))
        .collect();

    let x = rotation * Complex64::new(0.5, 0.0);

    assert_complex_close(b(1, x, &knots, 1), Complex64::new(0.5, 0.0));
}

#[test]
fn complex_rotation_transforms_derivative_by_inverse_rotation() {
    let theta = std::f64::consts::PI / 6.0;
    let rotation = Complex64::new(theta.cos(), theta.sin());

    let real_knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];

    let knots: Vec<Complex64> = real_knots
        .into_iter()
        .map(|t| rotation * Complex64::new(t, 0.0))
        .collect();

    let x = rotation * Complex64::new(0.5, 0.0);

    let expected = Complex64::new(1.0, 0.0) / rotation;

    assert_complex_close(db(1, x, &knots, 1), expected);
}

#[test]
fn final_knot_is_excluded_by_half_open_interval_convention() {
    let knots = [0.0, 1.0, 2.0];

    assert_close(b(1, 2.0, &knots, 0), 0.0);
}
