//! B-spline bases defined by a knot vector, basis count, and order.

use crate::error::BSplineBasisError;
use crate::quadrature::GaussLegendre;
use crate::{KnotVector, Transformation};

#[cfg(feature = "dumping")]
use std::path::Path;

#[cfg(feature = "projection")]
use nalgebra_sparse::{CooMatrix, CsrMatrix};

/// A B-spline basis with transformed knots and order equal to degree plus one.
pub struct BSplineBasis<T: Transformation> {
    n_basis: usize,
    order: usize,
    knot_vector: KnotVector<T>,
}

impl<T: Transformation> BSplineBasis<T> {
    /// Constructs a basis from its number of basis functions, order, and knot vector.
    ///
    /// The knot count includes repetitions and must equal `n_basis + order`.
    ///
    /// # Errors
    ///
    /// Returns [`BSplineBasisError::InvalidBasis`] if the knot count does not
    /// equal `n_basis + order`.
    pub fn new(
        n_basis: usize,
        order: usize,
        knot_vector: KnotVector<T>,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(n_basis, order, knot_vector.as_slice())?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }

    /// Evaluates basis function `i` at the transformed coordinate of `x`.
    ///
    /// `x` is expressed in the original, unmapped domain. Knot intervals are
    /// half-open, so evaluation at the final knot returns zero.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.n_basis()` or the order is zero.
    pub fn b(&self, i: usize, x: f64) -> T::Output {
        crate::core::evaluation::b(i, self.knot_vector.map(x), self.knots(), self.degree())
    }

    /// Evaluates the first derivative of basis function `i` at the transformed
    /// coordinate of `x`.
    ///
    /// `x` is expressed in the original, unmapped domain. The derivative is with
    /// respect to the transformed coordinate; no transformation chain-rule
    /// factor is applied. Degree-zero basis functions have zero derivative.
    ///
    /// # Panics
    ///
    /// Panics if the order is zero. An out-of-range basis index may also panic.
    pub fn db(&self, i: usize, x: f64) -> T::Output {
        crate::core::evaluation::db(i, self.knot_vector.map(x), self.knots(), self.degree())
    }

    /// Integrates the overlap element `∫ B_i(z) B_j(z) dz`.
    ///
    /// Uses the supplied quadrature rule on each nonempty knot span
    /// within the shared support. Disjoint supports return zero. Products are
    /// bilinear: neither basis function is complex-conjugated. Integration uses
    /// the transformed coordinate measure `dz`.
    ///
    /// # Panics
    ///
    /// May panic if either basis index is out of range or the order is zero.
    pub fn integrate_overlap(&self, i: usize, j: usize, quadrature: &GaussLegendre) -> T::Output {
        crate::core::integration::integrate(
            i,
            j,
            self.knots(),
            self.degree(),
            quadrature.roots(),
            quadrature.weights(),
            crate::core::integration::overlap_integrand,
        )
    }

    /// Integrates the kinetic element `½ ∫ B_i′(z) B_j′(z) dz`.
    ///
    /// Derivatives are taken with respect to the transformed coordinate.
    ///
    /// Uses the supplied quadrature rule on each nonempty knot span
    /// within the shared support. Disjoint supports return zero. Products are
    /// bilinear: neither basis function is complex-conjugated. Integration uses
    /// the transformed coordinate measure `dz`.
    ///
    /// # Panics
    ///
    /// May panic if either basis index is out of range or the order is zero.
    pub fn integrate_kinetic(&self, i: usize, j: usize, quadrature: &GaussLegendre) -> T::Output {
        crate::core::integration::integrate(
            i,
            j,
            self.knots(),
            self.degree(),
            quadrature.roots(),
            quadrature.weights(),
            crate::core::integration::kinetic_integrand,
        )
    }

    /// Integrates the potential element `∫ B_i(z) V(z) B_j(z) dz`.
    ///
    /// `potential` receives a transformed coordinate and returns a value of the
    /// same scalar type. For complex scaling, it is evaluated on the complex
    /// contour. It is not called on zero-width spans or for disjoint supports.
    ///
    /// Uses the supplied quadrature rule on each nonempty knot span
    /// within the shared support. Disjoint supports return zero. Products are
    /// bilinear: neither basis function is complex-conjugated. Integration uses
    /// the transformed coordinate measure `dz`.
    ///
    /// # Panics
    ///
    /// May panic if either basis index is out of range or the order is zero.
    pub fn integrate_potential<V: Fn(T::Output) -> T::Output>(
        &self,
        i: usize,
        j: usize,
        potential: V,
        quadrature: &GaussLegendre,
    ) -> T::Output {
        crate::core::integration::integrate(
            i,
            j,
            self.knots(),
            self.degree(),
            quadrature.roots(),
            quadrature.weights(),
            crate::core::integration::potential_integrand(potential),
        )
    }

    /// Writes sampled basis values and first derivatives to a `NumPy` `.npz` archive.
    ///
    /// Available with the `dumping` feature. Creates missing parent directories
    /// and overwrites any existing file at `path`.
    ///
    /// The archive contains the following arrays:
    ///
    /// - `positions`: `n_samples` evenly spaced coordinates in the original,
    ///   unmapped domain, including both endpoints when `n_samples >= 2`.
    /// - `basis_values`: values with shape `(n_samples, n_basis)`, with samples
    ///   as rows and basis functions as columns.
    /// - `d_basis_values`: first derivatives with the same shape, taken with
    ///   respect to the transformed coordinate, as in [`Self::db`].
    /// - `knots`: transformed knot coordinates, including repetitions.
    ///
    /// Values and derivatives use the transformation's scalar type. Evaluation
    /// at the final knot returns zero because knot intervals are half-open.
    ///
    /// # Errors
    ///
    /// Returns an error if creating directories or the output file fails, or
    /// if writing or finalizing the archive fails.
    ///
    /// # Panics
    ///
    /// May panic if array dimensions overflow or basis evaluation panics
    /// (for example, when the order is zero).
    #[cfg(feature = "dumping")]
    pub fn dump(
        &self,
        path: impl AsRef<Path>,
        n_samples: usize,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        T::Output: ndarray_npy::WritableElement,
    {
        use ndarray::{Array1, Array2};
        use ndarray_npy::NpzWriter;

        use std::fs::{self, File};

        let path = path.as_ref();

        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }

        let mut npz = NpzWriter::new(File::create(path)?);

        let (start, end) = self.knot_vector.domain();
        let positions = Array1::<f64>::linspace(start, end, n_samples);

        let mut basis_values = Array2::<T::Output>::zeros((n_samples, self.n_basis));
        let mut d_basis_values = Array2::<T::Output>::zeros((n_samples, self.n_basis));
        for (sample_idx, &x) in positions.iter().enumerate() {
            for i in 0..self.n_basis {
                basis_values[[sample_idx, i]] = self.b(i, x);
                d_basis_values[[sample_idx, i]] = self.db(i, x);
            }
        }

        npz.add_array("positions", &positions)?;
        npz.add_array("basis_values", &basis_values)?;
        npz.add_array("d_basis_values", &d_basis_values)?;
        npz.add_array("knots", &Array1::from_vec(self.knots().to_vec()))?;
        npz.finish()?;

        Ok(())
    }

    /// Saves expansion coefficients and a sampled target to a `NumPy` archive.
    ///
    /// Available with `dumping`. Writes `coefficients` with shape `(n_basis,)`,
    /// and `positions` and `target_values` with shape `(n_samples,)`. The target
    /// receives transformed coordinates. Positions use the original domain and
    /// the same evenly spaced grid as [`Self::dump`] for the same sample count.
    /// Basis samples are not included: dump the basis separately for plotting.
    /// Creates missing parent directories and overwrites an existing file.
    ///
    /// # Errors
    ///
    /// Returns an error if the coefficient count differs from `n_basis`, fewer
    /// than two samples are requested, or directory creation or archive writing
    /// fails.
    ///
    /// # Panics
    ///
    /// Panics if `function` panics.
    #[cfg(feature = "dumping")]
    pub fn dump_expansion<F: Fn(T::Output) -> T::Output>(
        &self,
        path: impl AsRef<Path>,
        coefficients: &[T::Output],
        function: F,
        n_samples: usize,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        T::Output: ndarray_npy::WritableElement,
    {
        use ndarray::Array1;
        use ndarray_npy::NpzWriter;
        use std::{fs, io};

        if coefficients.len() != self.n_basis() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "coefficient count must equal the number of basis functions",
            )
            .into());
        }
        if n_samples < 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "at least two target samples are required",
            )
            .into());
        }
        let (start, end) = self.knot_vector.domain();
        let positions = Array1::<f64>::linspace(start, end, n_samples);
        let target_values = positions.mapv(|x| function(self.knot_vector.map(x)));
        let path = path.as_ref();
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        let mut npz = NpzWriter::new(fs::File::create(path)?);
        npz.add_array("coefficients", &ndarray::ArrayView1::from(coefficients))?;
        npz.add_array("positions", &positions)?;
        npz.add_array("target_values", &target_values)?;
        npz.finish()?;
        Ok(())
    }

    /// Assembles the matrix with entries `½ ∫ B_i′(z) B_j′(z) dz` in CSR format.
    ///
    /// Available with the `projection` feature. Computes the upper support
    /// band and mirrors off-diagonal entries without complex conjugation.
    /// The resulting matrix is symmetric and has shape `(n_basis, n_basis)`.
    ///
    /// # Panics
    ///
    /// May panic if the basis order is zero.
    #[cfg(feature = "projection")]
    pub fn kinetic_matrix(&self, quadrature: &GaussLegendre) -> CsrMatrix<T::Output>
    where
        T::Output: std::fmt::Debug + std::ops::AddAssign + 'static,
    {
        let n = self.n_basis();
        let mut coo = CooMatrix::<T::Output>::new(n, n);

        for i in 0..n {
            let end = i.saturating_add(self.order()).min(n);
            for j in i..end {
                let value = self.integrate_kinetic(i, j, quadrature);
                coo.push(i, j, value);
                if i != j {
                    coo.push(j, i, value);
                }
            }
        }

        CsrMatrix::from(&coo)
    }

    /// Assembles the matrix with entries `∫ B_i(z) B_j(z) dz` in CSR format.
    ///
    /// Available with the `projection` feature. Computes the upper support
    /// band and mirrors off-diagonal entries without complex conjugation.
    /// The resulting matrix is symmetric and has shape `(n_basis, n_basis)`.
    ///
    /// # Panics
    ///
    /// May panic if the basis order is zero.
    #[cfg(feature = "projection")]
    pub fn overlap_matrix(&self, quadrature: &GaussLegendre) -> CsrMatrix<T::Output>
    where
        T::Output: std::fmt::Debug + std::ops::AddAssign + 'static,
    {
        let n = self.n_basis();
        let mut coo = CooMatrix::<T::Output>::new(n, n);

        for i in 0..n {
            let end = i.saturating_add(self.order()).min(n);
            for j in i..end {
                let value = self.integrate_overlap(i, j, quadrature);
                coo.push(i, j, value);
                if i != j {
                    coo.push(j, i, value);
                }
            }
        }

        CsrMatrix::from(&coo)
    }

    /// Projects `function` onto the basis by solving `S c = r`.
    ///
    /// Builds `S` with [`Self::overlap_matrix`] and integrates
    /// `r_i = ∫ B_i(z) function(z) dz` with the supplied quadrature.
    /// The function receives transformed coordinates; products use no
    /// conjugation. Returns coefficients in basis-function order.
    ///
    /// Available with `projection`, which requires a system LP64 LAPACK
    /// library. Uses a pivoted real or complex banded LU solve without
    /// converting the overlap matrix to dense storage.
    ///
    /// # Errors
    ///
    /// Returns an error for oversized dimensions, non-finite data, or a failed
    /// LAPACK solve (including a singular overlap matrix).
    ///
    /// # Panics
    ///
    /// May panic if basis order is zero or `function` panics.
    #[cfg(feature = "projection")]
    pub fn project<F: Fn(T::Output) -> T::Output>(
        &self,
        function: F,
        quadrature: &GaussLegendre,
    ) -> Result<Vec<T::Output>, crate::error::ProjectionError>
    where
        T::Output: crate::ProjectionScalar + std::fmt::Debug + std::ops::AddAssign + 'static,
    {
        use crate::{ProjectionScalar, error::ProjectionError};
        use num_complex::ComplexFloat;

        let n = self.n_basis();
        let bandwidth = self.degree().min(n.saturating_sub(1));
        let stride = bandwidth
            .checked_mul(3)
            .and_then(|v| v.checked_add(1))
            .ok_or(ProjectionError::SizeOverflow)?;
        let length = stride.checked_mul(n).ok_or(ProjectionError::SizeOverflow)?;
        for dimension in [n, bandwidth, stride] {
            i32::try_from(dimension).map_err(|_| ProjectionError::SizeOverflow)?;
        }
        let overlap = self.overlap_matrix(quadrature);
        let mut storage = vec![<T::Output as From<f64>>::from(0.0); length];
        for (row, col, &value) in overlap.triplet_iter() {
            // LAPACK AB[kl + ku + row - col, col], reserving kl pivot rows.
            let band_row = if row >= col {
                2 * bandwidth + (row - col)
            } else {
                2 * bandwidth - (col - row)
            };
            storage[col * stride + band_row] = value;
        }
        let mut load = Vec::with_capacity(n);
        for i in 0..n {
            load.push(crate::core::integration::integrate(
                i,
                i,
                self.knots(),
                self.degree(),
                quadrature.roots(),
                quadrature.weights(),
                |i, _, z, knots, degree| {
                    crate::core::evaluation::b(i, z, knots, degree) * function(z)
                },
            ));
        }
        if load
            .iter()
            .any(|x| !x.re().is_finite() || !x.im().is_finite())
        {
            return Err(ProjectionError::NonFiniteValues);
        }
        T::Output::solve_banded(n, bandwidth, &mut storage, &mut load)?;
        Ok(load)
    }

    /// Assembles the matrix with entries `∫ B_i(z) V(z) B_j(z) dz` in CSR format.
    ///
    /// Available with the `projection` feature. Computes the upper support
    /// band and mirrors off-diagonal entries without complex conjugation.
    /// The resulting matrix is symmetric and has shape `(n_basis, n_basis)`.
    ///
    /// # Panics
    ///
    /// May panic if the basis order is zero.
    #[cfg(feature = "projection")]
    pub fn potential_matrix<V: Fn(T::Output) -> T::Output>(
        &self,
        quadrature: &GaussLegendre,
        potential: V,
    ) -> CsrMatrix<T::Output>
    where
        T::Output: std::fmt::Debug + std::ops::AddAssign + 'static,
    {
        let n = self.n_basis();
        let mut coo = CooMatrix::<T::Output>::new(n, n);

        for i in 0..n {
            let end = i.saturating_add(self.order()).min(n);
            for j in i..end {
                let value = self.integrate_potential(i, j, &potential, quadrature);
                coo.push(i, j, value);
                if i != j {
                    coo.push(j, i, value);
                }
            }
        }

        CsrMatrix::from(&coo)
    }

    /// Returns the number of basis functions.
    pub fn n_basis(&self) -> usize {
        self.n_basis
    }

    /// Returns the spline order, equal to the polynomial degree plus one.
    pub fn order(&self) -> usize {
        self.order
    }

    /// Returns the polynomial degree, equal to `order - 1`.
    ///
    /// Requires a nonzero order; construction currently checks only the knot count.
    pub fn degree(&self) -> usize {
        self.order - 1
    }

    /// Returns the transformed knots, including repetitions.
    pub fn knots(&self) -> &[T::Output] {
        self.knot_vector.as_slice()
    }

    /// Checks that the knot count, including repetitions, equals `n_basis + order`.
    ///
    /// This does not check that the order is positive or that `n_basis >= order`.
    ///
    /// # Errors
    ///
    /// Returns [`BSplineBasisError::InvalidBasis`] if the knot count does not
    /// equal `n_basis + order`.
    fn validate(
        n_basis: usize,
        order: usize,
        knots: &[T::Output],
    ) -> Result<(), BSplineBasisError> {
        if knots.len() != n_basis + order {
            return Err(BSplineBasisError::InvalidBasis { n_basis, order });
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests;
