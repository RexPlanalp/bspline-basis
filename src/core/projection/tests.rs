use super::{ProjectionError, ProjectionScalar};
use crate::BandMatrix;
use num_complex::Complex64;

#[test]
fn real_positive_definite_band_solve_recovers_known_solution() {
    let matrix = BandMatrix::from_fn(3, 1, |i, j| if i == j { 4.0 } else { 1.0 });
    let actual = f64::solve_overlap(&matrix, vec![6.0, 8.0, -2.0]).unwrap();
    for (actual, expected) in actual.iter().zip([1.0, 2.0, -1.0]) {
        assert!((actual - expected).abs() < 1e-12);
    }
}

#[test]
fn complex_band_solve_handles_symmetric_nonhermitian_matrix() {
    let diagonal = Complex64::new(4.0, 1.0);
    let off_diagonal = Complex64::new(1.0, 2.0);
    let matrix = BandMatrix::from_fn(4, 1, |i, j| if i == j { diagonal } else { off_diagonal });
    let expected = [
        Complex64::new(1.0, -2.0),
        Complex64::new(0.0, 3.0),
        Complex64::new(-1.0, 0.5),
        Complex64::new(2.0, 1.0),
    ];
    let load = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| matrix.get(i, j).unwrap() * expected[j])
                .sum()
        })
        .collect();
    let actual = Complex64::solve_overlap(&matrix, load).unwrap();
    for (actual, expected) in actual.iter().zip(expected) {
        assert!((actual - expected).norm() < 1e-12);
    }
}

#[test]
fn singular_and_non_positive_definite_systems_return_errors() {
    let real = BandMatrix::from_fn(2, 0, |_, _| 0.0);
    assert!(matches!(
        f64::solve_overlap(&real, vec![1.0; 2]),
        Err(ProjectionError::Lapack {
            routine: "DPBSV",
            info: 1
        })
    ));
    let complex = BandMatrix::from_fn(2, 0, |_, _| Complex64::new(0.0, 0.0));
    assert!(matches!(
        Complex64::solve_overlap(&complex, vec![Complex64::new(1.0, 0.0); 2]),
        Err(ProjectionError::Lapack {
            routine: "ZGBSV",
            info: 1
        })
    ));
}

#[test]
fn invalid_data_is_rejected_before_calling_lapack() {
    let matrix = BandMatrix::from_fn(2, 0, |_, _| 1.0);
    assert_eq!(
        f64::solve_overlap(&matrix, vec![1.0]),
        Err(ProjectionError::InvalidDimensions)
    );
    assert_eq!(
        f64::solve_overlap(&matrix, vec![f64::NAN, 1.0]),
        Err(ProjectionError::NonFiniteValues)
    );
    let nonfinite = BandMatrix::from_fn(2, 0, |_, _| f64::INFINITY);
    assert_eq!(
        f64::solve_overlap(&nonfinite, vec![1.0; 2]),
        Err(ProjectionError::NonFiniteValues)
    );
    let oversized = BandMatrix::<f64>::from_fn(0, i32::MAX as usize, |_, _| unreachable!());
    assert_eq!(
        f64::solve_overlap(&oversized, vec![]),
        Err(ProjectionError::SizeOverflow)
    );
}

#[test]
fn empty_system_needs_no_lapack_call() {
    let matrix = BandMatrix::<f64>::from_fn(0, 0, |_, _| unreachable!());
    assert_eq!(
        f64::solve_overlap(&matrix, vec![]).unwrap(),
        Vec::<f64>::new()
    );
    let matrix = BandMatrix::<Complex64>::from_fn(0, 0, |_, _| unreachable!());
    assert_eq!(
        Complex64::solve_overlap(&matrix, vec![]).unwrap(),
        Vec::<Complex64>::new()
    );
}
