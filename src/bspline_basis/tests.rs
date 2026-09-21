use super::{error::BSplineBasisError, BSplineBasis};

use crate::KnotVectorError;
use num_complex::Complex64;
use std::f64::consts::PI;

const TOL: f64 = 1e-12;

fn assert_slice_close(actual: &[f64], expected: &[f64]) {
    assert_eq!(
        actual.len(),
        expected.len(),
        "slice lengths differ"
    );

    for (i, (actual, expected)) in actual.iter().zip(expected.iter()).enumerate() {
        assert!(
            (actual - expected).abs() <= TOL,
            "values differ at index {i}: expected {expected}, got {actual}"
        );
    }
}

#[test]
fn real_basis_constructs_successfully() {
    let basis = BSplineBasis::<f64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
    )
    .unwrap();

    assert_eq!(basis.n_basis(), 4);
    assert_eq!(basis.order(), 2);
    assert_eq!(basis.degree(), 1);
}

#[test]
fn real_basis_has_expected_number_of_knots() {
    let n_basis = 4;
    let order = 2;

    let basis = BSplineBasis::<f64>::new(
        n_basis,
        order,
        0.0,
        3.0,
        6,
        1,
    )
    .unwrap();

    assert_eq!(basis.knots().len(), n_basis + order);
}

#[test]
fn real_basis_returns_expected_knots() {
    let basis = BSplineBasis::<f64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
    )
    .unwrap();

    assert_slice_close(
        basis.knots(),
        &[0.0, 0.6, 1.2, 1.8, 2.4, 3.0],
    );
}

#[test]
fn basis_rejects_zero_order() {
    let result = BSplineBasis::<f64>::new(
        4,
        0,
        0.0,
        3.0,
        4,
        1,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::InvalidOrder {
            order: 0,
        },
    );
}

#[test]
fn order_one_currently_produces_invalid_multiplicity() {
    let result = BSplineBasis::<f64>::new(
        4,
        1,
        0.0,
        3.0,
        5,
        1,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(
            KnotVectorError::InvalidMultiplicity {
                multiplicity: 0,
            },
        ),
    );
}

#[test]
fn real_basis_propagates_invalid_knot_range() {
    let result = BSplineBasis::<f64>::new(
        4,
        2,
        3.0,
        0.0,
        6,
        1,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(
            KnotVectorError::InvalidKnotRage {
                start: 3.0,
                end: 0.0,
            },
        ),
    );
}

#[test]
fn real_basis_propagates_non_finite_start() {
    let result = BSplineBasis::<f64>::new(
        4,
        2,
        f64::NAN,
        3.0,
        6,
        1,
    );

    assert!(matches!(
        result,
        Err(BSplineBasisError::KnotVector(
            KnotVectorError::InvalidKnotRage { .. }
        ))
    ));
}

#[test]
fn complex_basis_constructs_successfully() {
    let basis = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        1.0,
        PI / 4.0,
    )
    .unwrap();

    assert_eq!(basis.n_basis(), 4);
    assert_eq!(basis.order(), 2);
    assert_eq!(basis.degree(), 1);
    assert_eq!(basis.knots().len(), 6);
}

#[test]
fn complex_basis_contains_complex_knots_after_r0() {
    let basis = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        1.0,
        PI / 4.0,
    )
    .unwrap();

    assert!(
        basis
            .knots()
            .iter()
            .any(|knot| knot.im.abs() > TOL)
    );
}

#[test]
fn complex_basis_propagates_invalid_r0_below_start() {
    let result = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        -0.1,
        PI / 4.0,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(
            KnotVectorError::InvalidR0 {
                r0: -0.1,
            },
        ),
    );
}

#[test]
fn complex_basis_propagates_invalid_r0_above_end() {
    let result = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        3.1,
        PI / 4.0,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(
            KnotVectorError::InvalidR0 {
                r0: 3.1,
            },
        ),
    );
}

#[test]
fn complex_basis_propagates_zero_eta() {
    let result = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        1.0,
        0.0,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(
            KnotVectorError::InvalidEta {
                eta: 0.0,
            },
        ),
    );
}

#[test]
fn complex_basis_propagates_eta_equal_to_pi_over_two() {
    let result = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        1.0,
        PI / 2.0,
    );

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(
            KnotVectorError::InvalidEta {
                eta: PI / 2.0,
            },
        ),
    );
}

#[test]
fn complex_basis_propagates_non_finite_eta() {
    let result = BSplineBasis::<Complex64>::new(
        4,
        2,
        0.0,
        3.0,
        6,
        1,
        1.0,
        f64::NAN,
    );

    assert!(matches!(
        result,
        Err(BSplineBasisError::KnotVector(
            KnotVectorError::InvalidEta { .. }
        ))
    ));
}

#[test]
fn constructor_currently_uses_n_basis_plus_order_for_knot_count() {
    let basis = BSplineBasis::<f64>::new(
        5,
        3,
        0.0,
        4.0,
        999,
        999,
    )
    .unwrap();

    assert_eq!(basis.knots().len(), 8);
}