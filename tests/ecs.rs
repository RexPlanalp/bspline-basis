use bspline_basis::{
    BSplineBasis, BSplineBasisError, Ecs, EcsError, KnotVector, KnotVectorError, Transformation,
};
use std::error::Error;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

#[test]
fn ecs_constructor_preserves_parameters_and_maps_both_sides() {
    let ecs = Ecs::new(1.4, FRAC_PI_4, 0.0, 3.0).unwrap();
    assert_eq!(ecs.r0(), 1.4);
    assert_eq!(ecs.eta(), FRAC_PI_4);
    assert_eq!(ecs.map(1.0), 1.0.into());
    assert_eq!(ecs.map(1.4), 1.4.into());
    let mapped = ecs.map(2.4);
    assert!((mapped.re - (1.4 + FRAC_PI_4.cos())).abs() < 1e-12);
    assert!((mapped.im - FRAC_PI_4.sin()).abs() < 1e-12);
}

#[test]
fn ecs_accepts_transition_at_either_endpoint() {
    for r0 in [0.0, 3.0] {
        assert!(Ecs::new(r0, FRAC_PI_4, 0.0, 3.0).is_ok());
    }
}

#[test]
fn ecs_rejects_invalid_parameters_directly() {
    for r0 in [-0.1, 3.1, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(matches!(
            Ecs::new(r0, FRAC_PI_4, 0.0, 3.0),
            Err(EcsError::InvalidR0 { .. })
        ));
    }
    for eta in [
        0.0,
        -0.1,
        FRAC_PI_2,
        2.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert!(matches!(
            Ecs::new(1.0, eta, 0.0, 3.0),
            Err(EcsError::InvalidEta { .. })
        ));
    }
    for (start, end) in [
        (3.0, 0.0),
        (1.0, 1.0),
        (f64::NAN, 3.0),
        (0.0, f64::NAN),
        (f64::NEG_INFINITY, 3.0),
        (0.0, f64::INFINITY),
    ] {
        assert!(matches!(
            Ecs::new(1.0, FRAC_PI_4, start, end),
            Err(EcsError::InvalidRange { .. })
        ));
    }
}

#[test]
fn knot_vector_still_snaps_valid_transition_to_nearest_knot() {
    let knots = KnotVector::<Ecs>::new(0.0, 3.0, 6, 2, 1.4, FRAC_PI_4).unwrap();
    let mapped = knots.map(1.4);
    assert!((mapped.re - (1.0 + 0.4 * FRAC_PI_4.cos())).abs() < 1e-12);
    assert!((mapped.im - 0.4 * FRAC_PI_4.sin()).abs() < 1e-12);
}

#[test]
fn ecs_error_is_preserved_through_transparent_wrappers() {
    let error = BSplineBasis::<Ecs>::builder()
        .n_basis(4)
        .order(2)
        .start(0.0)
        .end(3.0)
        .r0(1.0)
        .eta(0.0)
        .build()
        .unwrap_err();
    let BSplineBasisError::KnotVector(knot_error) = &error else {
        panic!("expected a knot vector error, got {error:?}");
    };
    let KnotVectorError::Ecs(ecs_error) = knot_error else {
        panic!("expected an ECS error, got {knot_error:?}");
    };
    assert_eq!(ecs_error, &EcsError::InvalidEta { eta: 0.0 });
    assert!(ecs_error.source().is_none());
    assert!(knot_error.source().is_none());
    assert!(error.source().is_none());
    assert_eq!(knot_error.to_string(), ecs_error.to_string());
    assert_eq!(error.to_string(), ecs_error.to_string());
    assert!(error.to_string().contains("radians"));
}
