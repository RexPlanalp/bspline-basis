use super::BandMatrix;
use num_complex::Complex64;

#[test]
fn from_fn_visits_only_band_entries_in_column_order_and_zeros_padding() {
    let mut visited = Vec::new();
    let matrix = BandMatrix::from_fn(3, 1, |row, col| {
        visited.push((row, col));
        (10 * row + col + 1) as f64
    });
    assert_eq!(
        visited,
        vec![(0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (1, 2), (2, 2)]
    );
    assert_eq!(
        matrix.as_slice(),
        &[0.0, 1.0, 11.0, 2.0, 12.0, 22.0, 13.0, 23.0, 0.0]
    );
    assert_eq!(matrix.get(0, 2), Some(0.0));
    assert_eq!(matrix.get(2, 1), Some(22.0));
}

#[test]
fn from_fn_supports_empty_and_diagonal_matrices() {
    let empty = BandMatrix::<f64>::from_fn(0, 0, |_, _| panic!("no entries"));
    assert_eq!(empty.dimensions(), (0, 0));
    assert!(empty.as_slice().is_empty());
    let diagonal = BandMatrix::from_fn(3, 0, |row, col| {
        assert_eq!(row, col);
        row as f64
    });
    assert_eq!(diagonal.as_slice(), &[0.0, 1.0, 2.0]);
}

fn tridiagonal() -> BandMatrix<f64> {
    BandMatrix {
        nrows: 4,
        ncols: 4,
        bandwidth: 1,
        data: vec![
            99.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 99.0,
        ],
    }
}

#[test]
fn reports_dimensions_and_half_bandwidth() {
    let matrix = tridiagonal();
    assert_eq!(matrix.dimensions(), (4, 4));
    assert_eq!(matrix.bandwidth(), 1);
}

#[test]
fn reads_diagonal_and_both_band_edges() {
    let matrix = tridiagonal();
    let expected = [
        [1.0, 3.0, 0.0, 0.0],
        [2.0, 4.0, 6.0, 0.0],
        [0.0, 5.0, 7.0, 9.0],
        [0.0, 0.0, 8.0, 10.0],
    ];
    for (row, values) in expected.iter().enumerate() {
        for (col, &value) in values.iter().enumerate() {
            assert_eq!(matrix.get(row, col), Some(value), "({row}, {col})");
        }
    }
}

#[test]
fn rejects_coordinates_outside_matrix_even_if_outside_band() {
    let matrix = tridiagonal();
    for (row, col) in [(4, 0), (0, 4), (4, 4), (usize::MAX, 0), (0, usize::MAX)] {
        assert_eq!(matrix.get(row, col), None);
    }
}

#[test]
fn exposes_and_transfers_original_storage() {
    let matrix = tridiagonal();
    let expected = matrix.data.clone();
    assert_eq!(matrix.as_slice(), expected.as_slice());
    assert_eq!(matrix.into_vec(), expected);
}

#[test]
fn zero_bandwidth_stores_only_diagonal() {
    let matrix = BandMatrix {
        nrows: 3,
        ncols: 3,
        bandwidth: 0,
        data: vec![2.0, 4.0, 6.0],
    };
    assert_eq!(matrix.get(0, 0), Some(2.0));
    assert_eq!(matrix.get(2, 2), Some(6.0));
    assert_eq!(matrix.get(0, 2), Some(0.0));
    assert_eq!(matrix.get(2, 0), Some(0.0));
}

#[test]
fn rectangular_matrices_respect_each_dimension_and_padding() {
    let wide = BandMatrix {
        nrows: 2,
        ncols: 3,
        bandwidth: 1,
        data: vec![99.0, 1.0, 2.0, 3.0, 4.0, 99.0, 5.0, 99.0, 99.0],
    };
    assert_eq!(wide.get(1, 2), Some(5.0));
    assert_eq!(wide.get(0, 2), Some(0.0));
    assert_eq!(wide.get(2, 1), None);

    let tall = BandMatrix {
        nrows: 3,
        ncols: 2,
        bandwidth: 1,
        data: vec![99.0, 1.0, 2.0, 3.0, 4.0, 5.0],
    };
    assert_eq!(tall.get(2, 1), Some(5.0));
    assert_eq!(tall.get(2, 0), Some(0.0));
    assert_eq!(tall.get(1, 2), None);
}

#[test]
fn empty_matrix_has_no_valid_coordinates() {
    let matrix = BandMatrix::<f64> {
        nrows: 0,
        ncols: 0,
        bandwidth: 0,
        data: vec![],
    };
    assert_eq!(matrix.get(0, 0), None);
    assert!(matrix.as_slice().is_empty());
}

#[test]
fn preserves_complex_entries_and_returns_complex_implicit_zero() {
    let value = Complex64::new(2.0, -3.0);
    let matrix = BandMatrix {
        nrows: 2,
        ncols: 2,
        bandwidth: 0,
        data: vec![value, value.conj()],
    };
    assert_eq!(matrix.get(0, 0), Some(value));
    assert_eq!(matrix.get(1, 1), Some(value.conj()));
    assert_eq!(matrix.get(0, 1), Some(Complex64::new(0.0, 0.0)));
}
