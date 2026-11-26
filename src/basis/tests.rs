use super::{BSplineBasis, error::BSplineBasisError};
use crate::EcsError;
use crate::KnotVectorError;
use crate::knot_vector::{Ecs, Identity};
use std::f64::consts::PI;

const TOL: f64 = 1e-12;

fn assert_slice_close(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len(), "slice lengths differ");

    for (i, (actual, expected)) in actual.iter().zip(expected.iter()).enumerate() {
        assert!(
            (actual - expected).abs() <= TOL,
            "values differ at index {i}: expected {expected}, got {actual}"
        );
    }
}

#[test]
fn real_basis_constructs_successfully() {
    let basis = BSplineBasis::<Identity>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .build()
        .unwrap();

    assert_eq!(basis.n_basis(), 4);
    assert_eq!(basis.order(), 2);
    assert_eq!(basis.degree(), 1);
}

#[test]
fn real_basis_has_expected_number_of_knots() {
    let n_basis = 4;
    let order = 2;

    let basis = BSplineBasis::<Identity>::builder()
        .n_basis(n_basis)
        .order(order)
        .start(0.0)
        .end(3.0)
        .build()
        .unwrap();

    assert_eq!(basis.knots().len(), n_basis + order);
}

#[test]
fn real_basis_returns_expected_knots() {
    let basis = BSplineBasis::<Identity>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .build()
        .unwrap();

    assert_slice_close(basis.knots(), &[0.0, 0.6, 1.2, 1.8, 2.4, 3.0]);
}

#[test]
fn basis_rejects_zero_order() {
    let result = BSplineBasis::<Identity>::builder()
        .n_basis(4)
        .order(0)
        .start(0.0)
        .end(3.0)
        .build();

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::InvalidOrder { order: 0 },
    );
}

#[test]
fn real_basis_propagates_invalid_knot_range() {
    let result = BSplineBasis::<Identity>::builder()
        .n_basis(4)
        .order(2)
        .start(3.0)
        .end(0.0)
        .build();

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(KnotVectorError::InvalidKnotRange {
            start: 3.0,
            end: 0.0,
        },),
    );
}

#[test]
fn real_basis_propagates_non_finite_start() {
    let result = BSplineBasis::<Identity>::builder()
        .n_basis(4)
        .order(2)
        .start(f64::NAN)
        .end(3.0)
        .build();

    assert!(matches!(
        result,
        Err(BSplineBasisError::KnotVector(
            KnotVectorError::InvalidKnotRange { .. }
        ))
    ));
}

#[test]
fn complex_basis_constructs_successfully() {
    let basis = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(1.0)
        .eta(PI / 4.0)
        .build()
        .unwrap();

    assert_eq!(basis.n_basis(), 4);
    assert_eq!(basis.order(), 2);
    assert_eq!(basis.degree(), 1);
    assert_eq!(basis.knots().len(), 6);
}

#[test]
fn complex_basis_contains_complex_knots_after_r0() {
    let basis = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(1.0)
        .eta(PI / 4.0)
        .build()
        .unwrap();

    assert!(basis.knots().iter().any(|knot| knot.im.abs() > TOL));
}

#[test]
fn complex_basis_propagates_invalid_r0_below_start() {
    let result = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(-0.1)
        .eta(PI / 4.0)
        .build();

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(KnotVectorError::Ecs(EcsError::InvalidR0 {
            r0: -0.1,
            start: 0.0,
            end: 3.0
        }),),
    );
}

#[test]
fn complex_basis_propagates_invalid_r0_above_end() {
    let result = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(3.1)
        .eta(PI / 4.0)
        .build();

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(KnotVectorError::Ecs(EcsError::InvalidR0 {
            r0: 3.1,
            start: 0.0,
            end: 3.0
        }),),
    );
}

#[test]
fn complex_basis_propagates_zero_eta() {
    let result = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(1.0)
        .eta(0.0)
        .build();

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(KnotVectorError::Ecs(EcsError::InvalidEta { eta: 0.0 }),),
    );
}

#[test]
fn complex_basis_propagates_eta_equal_to_pi_over_two() {
    let result = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(1.0)
        .eta(PI / 2.0)
        .build();

    assert_eq!(
        result.unwrap_err(),
        BSplineBasisError::KnotVector(KnotVectorError::Ecs(EcsError::InvalidEta { eta: PI / 2.0 }),),
    );
}

#[test]
fn complex_basis_propagates_non_finite_eta() {
    let result = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(1.0)
        .eta(f64::NAN)
        .build();

    assert!(matches!(
        result,
        Err(BSplineBasisError::KnotVector(KnotVectorError::Ecs(
            EcsError::InvalidEta { .. }
        )))
    ));
}

#[test]
fn constructor_currently_uses_n_basis_plus_order_for_knot_count() {
    let basis = BSplineBasis::<Identity>::builder()
        .n_basis(5)
        .order(3)
        .start(0.0)
        .end(4.0)
        .build()
        .unwrap();

    assert_eq!(basis.knots().len(), 8);
}
