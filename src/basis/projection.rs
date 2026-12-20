//! Real and complex projection implementations backed by LAPACK band solvers.

use super::BSplineBasis;
use crate::error::ProjectionError;
use crate::{BSplineScalar, GaussLegendre, Identity, SharpEcs, Transformation};
use num_complex::{Complex64, ComplexFloat};

struct BandSystem<S> {
    n: i32,
    bandwidth: i32,
    stride: i32,
    storage: Vec<S>,
    load: Vec<S>,
}

impl<T: Transformation> BSplineBasis<T> {
    fn projection_system<F: Fn(T::Output) -> T::Output>(
        &self,
        function: F,
        quadrature: &GaussLegendre,
    ) -> Result<BandSystem<T::Output>, ProjectionError>
    where
        T::Output: std::fmt::Debug + std::ops::AddAssign + 'static,
    {
        let n = self.n_basis();
        let bandwidth = self.degree().min(n.saturating_sub(1));
        let stride = bandwidth
            .checked_mul(3)
            .and_then(|v| v.checked_add(1))
            .ok_or(ProjectionError::SizeOverflow)?;
        let length = stride.checked_mul(n).ok_or(ProjectionError::SizeOverflow)?;
        let n_lapack = i32::try_from(n).map_err(|_| ProjectionError::SizeOverflow)?;
        let bandwidth_lapack =
            i32::try_from(bandwidth).map_err(|_| ProjectionError::SizeOverflow)?;
        let stride_lapack = i32::try_from(stride).map_err(|_| ProjectionError::SizeOverflow)?;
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
        if storage
            .iter()
            .chain(&load)
            .any(|x| !x.re().is_finite() || !x.im().is_finite())
        {
            return Err(ProjectionError::NonFiniteValues);
        }
        Ok(BandSystem {
            n: n_lapack,
            bandwidth: bandwidth_lapack,
            stride: stride_lapack,
            storage,
            load,
        })
    }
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

impl BSplineBasis<Identity> {
    /// Projects a function onto this real basis by solving `S c = r`.
    ///
    /// Builds the CSR overlap matrix, packs it into general-band storage, and
    /// solves using LAPACK `DGBSV`. The load is
    /// `r_i = ∫ B_i(z) function(z) dz`, with transformed coordinates and no
    /// conjugation. Returns coefficients in basis-function order.
    ///
    /// Available with `projection`; requires a system LP64 LAPACK library.
    ///
    /// # Errors
    ///
    /// Returns an error for oversized dimensions, non-finite data, or a failed
    /// LAPACK solve (including a singular overlap matrix).
    ///
    /// # Panics
    ///
    /// May panic if the basis order is zero or `function` panics.
    pub fn project<F: Fn(f64) -> f64>(
        &self,
        function: F,
        quadrature: &GaussLegendre,
    ) -> Result<Vec<f64>, ProjectionError> {
        let mut system = self.projection_system(function, quadrature)?;
        if system.n == 0 {
            return Ok(system.load);
        }
        let mut pivots = vec![0; system.load.len()];
        let mut info = 0;
        // SAFETY: projection_system checks dimensions fit i32 and allocates
        // (3*bandwidth + 1)*n band entries and n RHS entries. There are n pivot
        // entries, one RHS, and kl = ku = bandwidth. Buffers do not alias.
        unsafe {
            lapack::dgbsv(
                system.n,
                system.bandwidth,
                system.bandwidth,
                1,
                &mut system.storage,
                system.stride,
                &mut pivots,
                &mut system.load,
                system.n,
                &mut info,
            );
        }
        finish("DGBSV", info, system.load)
    }
}

impl BSplineBasis<SharpEcs> {
    /// Projects a function onto this complex basis by solving `S c = r`.
    ///
    /// Builds the CSR overlap matrix, packs it into general-band storage, and
    /// solves using LAPACK `ZGBSV`. The load is
    /// `r_i = ∫ B_i(z) function(z) dz`, with transformed coordinates and no
    /// conjugation. Returns coefficients in basis-function order.
    ///
    /// Available with `projection`; requires a system LP64 LAPACK library.
    ///
    /// # Errors
    ///
    /// Returns an error for oversized dimensions, non-finite data, or a failed
    /// LAPACK solve (including a singular overlap matrix).
    ///
    /// # Panics
    ///
    /// May panic if the basis order is zero or `function` panics.
    pub fn project<F: Fn(Complex64) -> Complex64>(
        &self,
        function: F,
        quadrature: &GaussLegendre,
    ) -> Result<Vec<Complex64>, ProjectionError> {
        let mut system = self.projection_system(function, quadrature)?;
        if system.n == 0 {
            return Ok(system.load);
        }
        let mut pivots = vec![0; system.load.len()];
        let mut info = 0;
        // SAFETY: projection_system checks dimensions fit i32 and allocates
        // (3*bandwidth + 1)*n band entries and n RHS entries. There are n pivot
        // entries, one RHS, and kl = ku = bandwidth. Buffers do not alias.
        unsafe {
            lapack::zgbsv(
                system.n,
                system.bandwidth,
                system.bandwidth,
                1,
                &mut system.storage,
                system.stride,
                &mut pivots,
                &mut system.load,
                system.n,
                &mut info,
            );
        }
        finish("ZGBSV", info, system.load)
    }
}
