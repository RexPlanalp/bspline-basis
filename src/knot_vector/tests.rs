use super::{Ecs, Identity, Transformation};
use super::{KnotVector, KnotVectorError};
use crate::EcsError;

use num_complex::Complex64;
use std::f64::consts::PI;

#[test]
fn real_knot_vector_constructs_valid_knots() {
    let knot_vector = KnotVector::<Identity>::new(0.0, 3.0, 6, 2).unwrap();

    assert_eq!(knot_vector.knots, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0],);
}

#[test]
fn real_knot_vector_rejects_equal_start_and_end() {
    let result = KnotVector::<Identity>::new(1.0, 1.0, 6, 2);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::InvalidKnotRange {
            start: 1.0,
            end: 1.0,
        },
    );
}

#[test]
fn real_knot_vector_rejects_start_greater_than_end() {
    let result = KnotVector::<Identity>::new(2.0, 1.0, 6, 2);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::InvalidKnotRange {
            start: 2.0,
            end: 1.0,
        },
    );
}

#[test]
fn real_knot_vector_rejects_non_finite_start() {
    let result = KnotVector::<Identity>::new(f64::NAN, 1.0, 6, 2);

    assert!(matches!(
        result,
        Err(KnotVectorError::InvalidKnotRange { .. })
    ));
}

#[test]
fn real_knot_vector_rejects_non_finite_end() {
    let result = KnotVector::<Identity>::new(0.0, f64::INFINITY, 6, 2);

    assert!(matches!(
        result,
        Err(KnotVectorError::InvalidKnotRange { .. })
    ));
}

#[test]
fn real_knot_vector_rejects_zero_multiplicity() {
    let result = KnotVector::<Identity>::new(0.0, 1.0, 6, 0);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::InvalidMultiplicity { multiplicity: 0 },
    );
}

#[test]
fn real_knot_vector_rejects_too_few_knots() {
    let result = KnotVector::<Identity>::new(0.0, 1.0, 3, 2);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::TooFewKnots {
            n_knots: 3,
            multiplicity: 2,
        },
    );
}

#[test]
fn real_knot_vector_accepts_minimum_number_of_knots() {
    let knot_vector = KnotVector::<Identity>::new(0.0, 1.0, 4, 2).unwrap();

    assert_eq!(knot_vector.knots.len(), 4);
}

#[test]
fn complex_knot_vector_constructs_valid_ecs_knots() {
    let start = 0.0;
    let end = 3.0;
    let n_knots = 6;
    let multiplicity = 2;
    let r0 = 1.0;
    let eta = PI / 4.0;

    let knot_vector = KnotVector::<Ecs>::new(start, end, n_knots, multiplicity, r0, eta).unwrap();

    let real_knots = crate::core::build_linear_knots(start, end, n_knots, multiplicity);

    let r0 = crate::core::snap(&real_knots, r0);

    let transform = Ecs::new(r0, eta, start, end).unwrap();

    let expected: Vec<Complex64> = real_knots.iter().map(|x| transform.map(*x)).collect();

    assert_eq!(knot_vector.knots, expected);
}

#[test]
fn complex_knot_vector_has_requested_number_of_knots() {
    let knot_vector = KnotVector::<Ecs>::new(0.0, 3.0, 8, 2, 1.0, PI / 4.0).unwrap();

    assert_eq!(knot_vector.knots.len(), 8);
}

#[test]
fn complex_knot_vector_rejects_r0_below_start() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, -0.1, PI / 4.0);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::Ecs(EcsError::InvalidR0 {
            r0: -0.1,
            start: 0.0,
            end: 3.0
        }),
    );
}

#[test]
fn complex_knot_vector_rejects_r0_above_end() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 3.1, PI / 4.0);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::Ecs(EcsError::InvalidR0 {
            r0: 3.1,
            start: 0.0,
            end: 3.0
        }),
    );
}

#[test]
fn complex_knot_vector_accepts_r0_at_start() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 0.0, PI / 4.0);

    assert!(result.is_ok());
}

#[test]
fn complex_knot_vector_accepts_r0_at_end() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 3.0, PI / 4.0);

    assert!(result.is_ok());
}

#[test]
fn complex_knot_vector_rejects_non_finite_r0() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, f64::NAN, PI / 4.0);

    assert!(matches!(
        result,
        Err(KnotVectorError::Ecs(EcsError::InvalidR0 { .. }))
    ));
}

#[test]
fn complex_knot_vector_rejects_zero_eta() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 1.0, 0.0);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::Ecs(EcsError::InvalidEta { eta: 0.0 }),
    );
}

#[test]
fn complex_knot_vector_rejects_negative_eta() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 1.0, -0.1);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::Ecs(EcsError::InvalidEta { eta: -0.1 }),
    );
}

#[test]
fn complex_knot_vector_rejects_eta_equal_to_pi_over_two() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 1.0, PI / 2.0);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::Ecs(EcsError::InvalidEta { eta: PI / 2.0 }),
    );
}

#[test]
fn complex_knot_vector_rejects_eta_greater_than_pi_over_two() {
    let eta = PI / 2.0 + 0.1;

    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 1.0, eta);

    assert_eq!(
        result.unwrap_err(),
        KnotVectorError::Ecs(EcsError::InvalidEta { eta: eta }),
    );
}

#[test]
fn complex_knot_vector_rejects_non_finite_eta() {
    let result = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 1.0, f64::NAN);

    assert!(matches!(
        result,
        Err(KnotVectorError::Ecs(EcsError::InvalidEta { .. }))
    ));
}

#[test]
fn complex_constructor_applies_common_validation_first() {
    let result = KnotVector::<Ecs>::new(3.0, 0.0, 6, 2, 1.0, PI / 4.0);

    assert!(matches!(
        result,
        Err(KnotVectorError::InvalidKnotRange { .. })
    ));
}
