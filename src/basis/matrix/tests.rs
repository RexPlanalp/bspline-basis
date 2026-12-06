use crate::{BSplineBasis, BSplineBasisError, Ecs, Identity};
use num_complex::Complex64;

fn real_basis(order: usize) -> BSplineBasis<Identity> {
    BSplineBasis::<Identity>::builder()
        .n_basis(16)
        .order(order)
        .start(0.0)
        .end(18.0)
        .build()
        .unwrap()
}

#[test]
fn linear_kinetic_and_overlap_match_analytic_integrals() {
    let basis = real_basis(2);
    let kinetic = basis.kinetic();
    let overlap = basis.overlap();
    let knots = basis.knots();
    let h = knots[1] - knots[0];
    assert_eq!(kinetic.dimensions(), (16, 16));
    assert_eq!(overlap.bandwidth(), 1);
    for i in 0usize..16 {
        for j in 0usize..16 {
            let (k, s) = match i.abs_diff(j) {
                0 => (1.0 / h, 2.0 * h / 3.0),
                1 => (-0.5 / h, h / 6.0),
                _ => (0.0, 0.0),
            };
            assert!((kinetic.get(i, j).unwrap() - k).abs() < 1e-12);
            assert!((overlap.get(i, j).unwrap() - s).abs() < 1e-12);
        }
    }
}

#[test]
fn quadratic_potential_matches_analytic_linear_basis_moments() {
    let basis = real_basis(2);
    let factor = 2.5;
    let matrix = basis.potential(|x| factor * x * x);
    let knots = basis.knots();
    let h = knots[1] - knots[0];
    for i in 0usize..16 {
        for j in 0usize..16 {
            let c = knots[i.min(j) + 1];
            let expected = match i.abs_diff(j) {
                0 => 2.0 * h * c * c / 3.0 + h.powi(3) / 15.0,
                1 => h * (c * c / 6.0 + c * h / 6.0 + h * h / 20.0),
                _ => 0.0,
            };
            assert!((matrix.get(i, j).unwrap() - factor * expected).abs() < 1e-10);
        }
    }
}

#[test]
fn all_supported_orders_assemble_and_constant_potential_matches_overlap() {
    for order in 1..=13 {
        let basis = real_basis(order);
        let kinetic = basis.kinetic();
        let overlap = basis.overlap();
        let potential = basis.potential(|_| 3.0);
        assert_eq!(kinetic.bandwidth(), order - 1);
        for i in 0usize..16 {
            assert!(overlap.get(i, i).unwrap() > 0.0);
            assert!(kinetic.get(i, i).unwrap() >= 0.0);
            for j in 0usize..16 {
                let k = kinetic.get(i, j).unwrap();
                let s = overlap.get(i, j).unwrap();
                assert!(k.is_finite() && s.is_finite());
                assert!((k - kinetic.get(j, i).unwrap()).abs() < 1e-11);
                assert!((potential.get(i, j).unwrap() - 3.0 * s).abs() < 1e-11);
                if order == 1 {
                    assert_eq!(k, 0.0);
                }
            }
        }
    }
}

#[test]
fn potential_quadrature_is_configurable_and_rejects_invalid_counts() {
    let basis = real_basis(2);
    for points in [0, 14, usize::MAX] {
        assert!(matches!(
            basis.potential_with_quadrature(|_| 1.0, points),
            Err(BSplineBasisError::InvalidQuadraturePoints { points: p }) if p == points
        ));
    }
    let exact = basis.potential(|x| x * x);
    let sufficient = basis.potential_with_quadrature(|x| x * x, 3).unwrap();
    let coarse = basis.potential_with_quadrature(|x| x * x, 1).unwrap();
    assert!((exact.get(0, 0).unwrap() - sufficient.get(0, 0).unwrap()).abs() < 1e-12);
    assert!((exact.get(0, 0).unwrap() - coarse.get(0, 0).unwrap()).abs() > 1e-3);
}

#[test]
fn complex_contour_matrices_follow_unconjugated_scaling() {
    let real = real_basis(4);
    let eta = 0.4;
    let complex = BSplineBasis::<Ecs>::builder()
        .n_basis(16)
        .order(4)
        .start(0.0)
        .end(18.0)
        .r0(0.0)
        .eta(eta)
        .build()
        .unwrap();
    let rotation = Complex64::from_polar(1.0, eta);
    let pairs = [
        (real.kinetic(), complex.kinetic(), rotation.conj()),
        (real.overlap(), complex.overlap(), rotation),
        (
            real.potential(|x| x * x),
            complex.potential(|x| x * x),
            rotation.powu(3),
        ),
    ];
    for (real, complex, scale) in pairs {
        for i in 0..16 {
            for j in 0..16 {
                let value = complex.get(i, j).unwrap();
                assert!((value - real.get(i, j).unwrap() * scale).norm() < 1e-9);
                assert!((value - complex.get(j, i).unwrap()).norm() < 1e-9);
            }
        }
    }
}
