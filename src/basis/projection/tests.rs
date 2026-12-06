use crate::{BSplineBasis, Ecs, Identity, ProjectionError};
use num_complex::Complex64;

fn real_basis(order: usize) -> BSplineBasis<Identity> {
    BSplineBasis::<Identity>::builder()
        .n_basis(16)
        .order(order)
        .start(0.0)
        .end(10.0)
        .build()
        .unwrap()
}

#[test]
fn real_projection_recovers_basis_coefficients_at_every_supported_order() {
    for order in 1..=13 {
        let basis = real_basis(order);
        let expected: Vec<_> = (0..16).map(|i| (i as f64 * 0.7).sin()).collect();
        let coefficients = basis
            .project(|x| {
                expected
                    .iter()
                    .enumerate()
                    .map(|(i, c)| c * basis.b(i, x))
                    .sum()
            })
            .unwrap();
        for (&actual, &expected) in coefficients.iter().zip(&expected) {
            assert!(
                (actual - expected).abs() < 1e-9,
                "order {order}: {actual} != {expected}"
            );
        }
    }
}

#[test]
fn cubic_projection_reconstructs_quadratic_function() {
    let basis = real_basis(4);
    let coefficients = basis.project(|x| x * (10.0 - x)).unwrap();
    for sample in 0..=100 {
        let x = sample as f64 / 10.0;
        let reconstructed: f64 = coefficients
            .iter()
            .enumerate()
            .map(|(i, c)| c * basis.b(i, x))
            .sum();
        assert!((reconstructed - x * (10.0 - x)).abs() < 1e-10);
    }
}

#[test]
fn piecewise_constant_projection_is_interval_average() {
    let basis = real_basis(1);
    let coefficients = basis.project(|x| x).unwrap();
    for (i, &coefficient) in coefficients.iter().enumerate() {
        let expected = (basis.knots()[i] + basis.knots()[i + 1]) / 2.0;
        assert!((coefficient - expected).abs() < 1e-12);
    }
}

#[test]
fn complex_projection_recovers_coefficients_across_ecs_transition() {
    let basis = BSplineBasis::<Ecs>::builder()
        .n_basis(12)
        .order(4)
        .start(0.0)
        .end(10.0)
        .r0(4.0)
        .eta(0.4)
        .build()
        .unwrap();
    let expected: Vec<_> = (0..12)
        .map(|i| Complex64::new((i as f64).sin(), (i as f64 * 0.3).cos()))
        .collect();
    let coefficients = basis
        .project(|z| {
            expected
                .iter()
                .enumerate()
                .map(|(i, c)| c * crate::core::b(i, z, basis.knots(), basis.degree()))
                .sum()
        })
        .unwrap();
    for (&actual, &expected) in coefficients.iter().zip(&expected) {
        assert!((actual - expected).norm() < 1e-10);
    }
}

#[test]
fn uniform_complex_rotation_projects_analytic_function_on_contour() {
    let basis = BSplineBasis::<Ecs>::builder()
        .n_basis(12)
        .order(4)
        .start(0.0)
        .end(10.0)
        .r0(0.0)
        .eta(0.4)
        .build()
        .unwrap();
    let endpoint = Complex64::from_polar(10.0, 0.4);
    let coefficients = basis.project(|z| z * (endpoint - z)).unwrap();
    for sample in 0..=100 {
        let x = sample as f64 / 10.0;
        let z = Complex64::from_polar(x, 0.4);
        let reconstructed: Complex64 = coefficients
            .iter()
            .enumerate()
            .map(|(i, c)| c * basis.b(i, x))
            .sum();
        assert!((reconstructed - z * (endpoint - z)).norm() < 1e-10);
    }
}

#[test]
fn configurable_quadrature_and_zero_function() {
    let basis = real_basis(4);
    assert!(basis.project(|_| 0.0).unwrap().iter().all(|&c| c == 0.0));
    let default = basis.project(|x| x * (10.0 - x)).unwrap();
    let explicit = basis
        .project_with_quadrature(|x| x * (10.0 - x), 4)
        .unwrap();
    for (a, b) in default.iter().zip(explicit) {
        assert!((a - b).abs() < 1e-10);
    }
    for points in [0, 14, usize::MAX] {
        assert_eq!(
            basis.project_with_quadrature(
                |_| panic!("invalid quadrature must return early"),
                points
            ),
            Err(ProjectionError::InvalidQuadraturePoints { points })
        );
    }
    assert_eq!(
        basis.project(|_| f64::NAN),
        Err(ProjectionError::NonFiniteValues)
    );
}
