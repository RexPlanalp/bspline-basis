use crate::{BSplineScalar, BandMatrix};
use num_complex::Complex64;
use thiserror::Error;

#[derive(Debug, Error, PartialEq)]
pub enum ProjectionError {
    #[error("Invalid quadrature point count: {points}; expected 1..=13")]
    InvalidQuadraturePoints { points: usize },
    #[error("The overlap matrix must be square and match the load vector length")]
    InvalidDimensions,
    #[error("Matrix storage exceeds LAPACK's supported dimensions")]
    SizeOverflow,
    #[error("Projection data or coefficients contain non-finite values")]
    NonFiniteValues,
    #[error("LAPACK {routine} failed with INFO={info}")]
    Lapack { routine: &'static str, info: i32 },
}

mod sealed {
    pub trait Sealed {}
    impl Sealed for f64 {}
    impl Sealed for num_complex::Complex64 {}
}

pub trait ProjectionScalar: BSplineScalar + sealed::Sealed {
    fn solve_overlap(
        matrix: &BandMatrix<Self>,
        load: Vec<Self>,
    ) -> Result<Vec<Self>, ProjectionError>;
}

struct Layout {
    n: i32,
    bandwidth: i32,
    leading_dimension: i32,
    length: usize,
}

fn layout<S: BSplineScalar>(
    matrix: &BandMatrix<S>,
    load: &[S],
    band_factor: usize,
) -> Result<Layout, ProjectionError> {
    let (rows, cols) = matrix.dimensions();
    if rows != cols || rows != load.len() {
        return Err(ProjectionError::InvalidDimensions);
    }
    let leading_dimension = matrix
        .bandwidth()
        .checked_mul(band_factor)
        .and_then(|n| n.checked_add(1))
        .ok_or(ProjectionError::SizeOverflow)?;
    let length = cols
        .checked_mul(leading_dimension)
        .ok_or(ProjectionError::SizeOverflow)?;
    let n = i32::try_from(rows).map_err(|_| ProjectionError::SizeOverflow)?;
    let bandwidth = i32::try_from(matrix.bandwidth()).map_err(|_| ProjectionError::SizeOverflow)?;
    let leading_dimension =
        i32::try_from(leading_dimension).map_err(|_| ProjectionError::SizeOverflow)?;
    if matrix
        .as_slice()
        .iter()
        .chain(load)
        .any(|x| !x.re().is_finite() || !x.im().is_finite())
    {
        return Err(ProjectionError::NonFiniteValues);
    }
    Ok(Layout {
        n,
        bandwidth,
        leading_dimension,
        length,
    })
}

fn finish<S: BSplineScalar>(
    routine: &'static str,
    info: i32,
    load: Vec<S>,
) -> Result<Vec<S>, ProjectionError> {
    if info != 0 {
        return Err(ProjectionError::Lapack { routine, info });
    }
    if load
        .iter()
        .any(|x| !x.re().is_finite() || !x.im().is_finite())
    {
        return Err(ProjectionError::NonFiniteValues);
    }
    Ok(load)
}

impl ProjectionScalar for f64 {
    fn solve_overlap(
        matrix: &BandMatrix<Self>,
        mut load: Vec<Self>,
    ) -> Result<Vec<Self>, ProjectionError> {
        let layout = layout(matrix, &load, 1)?;
        if layout.n == 0 {
            return Ok(load);
        }
        let bandwidth = matrix.bandwidth();
        let source_stride = 2 * bandwidth + 1;
        let stride = layout.leading_dimension as usize;
        let mut storage = vec![0.0; layout.length];
        for col in 0..load.len() {
            storage[col * stride..(col + 1) * stride].copy_from_slice(
                &matrix.as_slice()[col * source_stride..col * source_stride + stride],
            );
        }
        let mut info = 0;
        unsafe {
            lapack::dpbsv(
                b'U',
                layout.n,
                layout.bandwidth,
                1,
                &mut storage,
                layout.leading_dimension,
                &mut load,
                layout.n,
                &mut info,
            );
        }
        finish("DPBSV", info, load)
    }
}

impl ProjectionScalar for Complex64 {
    fn solve_overlap(
        matrix: &BandMatrix<Self>,
        mut load: Vec<Self>,
    ) -> Result<Vec<Self>, ProjectionError> {
        let layout = layout(matrix, &load, 3)?;
        if layout.n == 0 {
            return Ok(load);
        }
        let bandwidth = matrix.bandwidth();
        let source_stride = 2 * bandwidth + 1;
        let stride = layout.leading_dimension as usize;
        let mut storage = vec![Complex64::new(0.0, 0.0); layout.length];
        for col in 0..load.len() {
            let offset = col * stride + bandwidth;
            storage[offset..offset + source_stride].copy_from_slice(
                &matrix.as_slice()[col * source_stride..(col + 1) * source_stride],
            );
        }
        let mut pivots = vec![0; load.len()];
        let mut info = 0;
        unsafe {
            lapack::zgbsv(
                layout.n,
                layout.bandwidth,
                layout.bandwidth,
                1,
                &mut storage,
                layout.leading_dimension,
                &mut pivots,
                &mut load,
                layout.n,
                &mut info,
            );
        }
        finish("ZGBSV", info, load)
    }
}

#[cfg(test)]
mod tests;
