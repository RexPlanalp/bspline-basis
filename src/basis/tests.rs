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

#[cfg(feature = "projection")]
fn check_assembled_matrices<T: Transformation>(basis: &BSplineBasis<T>)
where
    T::Output: std::fmt::Debug + std::ops::AddAssign + 'static,
{
    use num_complex::ComplexFloat;

    let quadrature = GaussLegendre::new(4).unwrap();
    let coefficient = <T::Output as From<f64>>::from(3.0);
    let potential = |z| coefficient * z;
    let matrices = [
        basis.overlap_matrix(&quadrature),
        basis.kinetic_matrix(&quadrature),
        basis.potential_matrix(&quadrature, potential),
    ];
    let n = basis.n_basis();
    for (kind, matrix) in matrices.iter().enumerate() {
        assert_eq!((matrix.nrows(), matrix.ncols()), (n, n));
        for (i, j, _) in matrix.triplet_iter() {
            assert!(i.abs_diff(j) <= basis.degree());
        }
        for i in 0..n {
            for j in 0..n {
                let expected = match kind {
                    0 => basis.integrate_overlap(i, j, &quadrature),
                    1 => basis.integrate_kinetic(i, j, &quadrature),
                    _ => basis.integrate_potential(i, j, potential, &quadrature),
                };
                let actual = matrix.get_entry(i, j).unwrap().into_value();
                assert!((actual - expected).abs() < EPSILON);
                let mirrored = matrix.get_entry(j, i).unwrap().into_value();
                assert!((actual - mirrored).abs() < EPSILON);
            }
        }
    }
}

#[cfg(feature = "projection")]
#[test]
fn real_assembly_matches_individual_elements_and_support_band() {
    check_assembled_matrices(&basis(6, 3, Identity::new()));
}

#[cfg(feature = "projection")]
#[test]
fn complex_assembly_mirrors_without_conjugation() {
    let basis = basis(6, 3, SharpEcs::new(0.0, FRAC_PI_4).unwrap());
    check_assembled_matrices(&basis);
    let quadrature = GaussLegendre::new(4).unwrap();
    let matrix = basis.overlap_matrix(&quadrature);
    assert!(matrix.get_entry(0, 1).unwrap().into_value().im.abs() > EPSILON);
}

#[cfg(feature = "projection")]
#[test]
fn real_projection_reproduces_quadratic_and_solves_overlap_system() {
    let basis = basis(8, 3, Identity::new());
    let quadrature = GaussLegendre::new(4).unwrap();
    let function = |x| 1.0 + 2.0 * x + x * x;
    let coefficients = basis.project(function, &quadrature).unwrap();
    assert_eq!(coefficients.len(), basis.n_basis());
    for x in [0.0, 0.1, 0.4, 0.9, 1.1, 1.9] {
        let actual: f64 = coefficients
            .iter()
            .enumerate()
            .map(|(i, c)| c * basis.b(i, x))
            .sum();
        assert_abs_diff_eq!(actual, function(x), epsilon = 1e-11);
    }
    let overlap = basis.overlap_matrix(&quadrature);
    for i in 0..basis.n_basis() {
        let actual: f64 = (0..basis.n_basis())
            .map(|j| overlap.get_entry(i, j).unwrap().into_value() * coefficients[j])
            .sum();
        let expected = crate::core::integration::integrate(
            i,
            i,
            basis.knots(),
            basis.degree(),
            quadrature.roots(),
            quadrature.weights(),
            |i, _, z, knots, degree| crate::core::evaluation::b(i, z, knots, degree) * function(z),
        );
        assert_abs_diff_eq!(actual, expected, epsilon = EPSILON);
    }
}

#[cfg(feature = "projection")]
#[test]
fn complex_projection_reproduces_quadratic_across_ecs_cutoff() {
    let basis = basis(8, 3, SharpEcs::new(1.0, FRAC_PI_4).unwrap());
    let quadrature = GaussLegendre::new(4).unwrap();
    let function = |z: Complex64| z * z + Complex64::new(1.0, 0.5);
    let coefficients = basis.project(function, &quadrature).unwrap();
    for x in [0.0, 0.2, 0.8, 1.1, 1.5, 1.9] {
        let actual: Complex64 = coefficients
            .iter()
            .enumerate()
            .map(|(i, c)| c * basis.b(i, x))
            .sum();
        let expected = function(basis.knot_vector.map(x));
        assert!((actual - expected).norm() < 1e-11);
    }
}

#[cfg(feature = "projection")]
#[test]
fn projection_handles_diagonal_degree_zero_system() {
    let basis = basis(4, 1, Identity::new());
    let quadrature = GaussLegendre::new(1).unwrap();
    let coefficients = basis.project(|_| 3.0, &quadrature).unwrap();
    for c in coefficients {
        assert_abs_diff_eq!(c, 3.0, epsilon = EPSILON);
    }
}

#[cfg(feature = "projection")]
#[test]
fn projection_reports_singular_overlap() {
    use crate::error::ProjectionError;
    let quadrature = GaussLegendre::new(1).unwrap();
    let real = basis(2, 2, Identity::new());
    assert!(
        matches!(real.project(|_| 1.0, &quadrature), Err(ProjectionError::Lapack { routine: "DGBSV", info }) if info > 0)
    );
    let complex = basis(2, 2, SharpEcs::new(0.0, FRAC_PI_4).unwrap());
    assert!(
        matches!(complex.project(|_| Complex64::new(1.0, 0.0), &quadrature), Err(ProjectionError::Lapack { routine: "ZGBSV", info }) if info > 0)
    );
}

#[cfg(feature = "projection")]
#[test]
fn projection_rejects_nonfinite_function_values() {
    use crate::error::ProjectionError;
    let basis = basis(2, 2, Identity::new());
    let quadrature = GaussLegendre::new(2).unwrap();
    for value in [f64::NAN, f64::INFINITY] {
        assert!(matches!(
            basis.project(|_| value, &quadrature),
            Err(ProjectionError::NonFiniteValues)
        ));
    }
}

#[cfg(feature = "dumping")]
#[test]
fn expansion_dump_stores_complex_target_on_the_basis_grid() {
    use ndarray::{Array1, Array2};
    use ndarray_npy::NpzReader;
    use std::fs::File;
    let basis = basis(2, 2, SharpEcs::new(0.0, FRAC_PI_4).unwrap());
    let coefficients = [Complex64::new(1.0, 0.5), Complex64::new(2.0, -1.0)];
    let directory = std::env::temp_dir().join(format!(
        "bspline-expansion-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let expansion_path = directory.join("expansion.npz");
    let basis_path = directory.join("basis.npz");
    basis.dump(&basis_path, 5).unwrap();
    basis
        .dump_expansion(&expansion_path, &coefficients, |z| z * z, 5)
        .unwrap();
    let mut expansion = NpzReader::new(File::open(&expansion_path).unwrap()).unwrap();
    assert_eq!(expansion.names().unwrap().len(), 3);
    let stored: Array1<Complex64> = expansion.by_name("coefficients").unwrap();
    assert_eq!(stored.as_slice().unwrap(), coefficients);
    let positions: Array1<f64> = expansion.by_name("positions").unwrap();
    let target: Array1<Complex64> = expansion.by_name("target_values").unwrap();
    let mut dumped_basis = NpzReader::new(File::open(&basis_path).unwrap()).unwrap();
    let basis_positions: Array1<f64> = dumped_basis.by_name("positions").unwrap();
    let values: Array2<Complex64> = dumped_basis.by_name("basis_values").unwrap();
    assert_eq!(positions, basis_positions);
    assert_eq!(values.dim(), (5, 2));
    for (&x, &actual) in positions.iter().zip(&target) {
        let z = basis.knot_vector.map(x);
        assert!((actual - z * z).norm() < EPSILON);
    }
    drop(expansion);
    drop(dumped_basis);
    std::fs::remove_dir_all(directory).unwrap();
}

#[cfg(feature = "dumping")]
#[test]
fn expansion_dump_rejects_invalid_arguments_before_writing() {
    let basis = basis(2, 2, Identity::new());
    let path = std::env::temp_dir().join(format!(
        "bspline-invalid-expansion-{}.npz",
        std::process::id()
    ));
    assert!(basis.dump_expansion(&path, &[1.0], |x| x, 5).is_err());
    assert!(basis.dump_expansion(&path, &[1.0, 2.0], |x| x, 1).is_err());
    assert!(!path.exists());
}
