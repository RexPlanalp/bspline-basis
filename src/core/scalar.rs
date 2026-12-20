use num_complex::ComplexFloat;
use num_traits::AsPrimitive;

/// A scalar type supported by the B-spline basis library.
///
/// Supports real and complex floating-point arithmetic through
/// the [`ComplexFloat`] trait.
pub trait BSplineScalar: ComplexFloat<Real = f64> + From<f64> {}

impl<T> BSplineScalar for T where T: ComplexFloat<Real = f64> + From<f64> {}

pub(crate) fn scalar<T: BSplineScalar>(value: impl AsPrimitive<f64>) -> T {
    <T as From<f64>>::from(value.as_())
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "This conversion must preserve the f64 value exactly."
    )]
    fn scalar_f64() {
        assert_eq!(scalar::<f64>(2.5), 2.5_f64);
    }

    #[test]
    fn scalar_complex64() {
        assert_eq!(scalar::<Complex64>(2.5), Complex64::new(2.5, 0.0));
    }
}

#[cfg(feature = "projection")]
mod projection {
    use super::BSplineScalar;
    use crate::error::ProjectionError;

    mod sealed {
        pub trait Sealed {}
        impl Sealed for f64 {}
        impl Sealed for num_complex::Complex64 {}
    }

    /// Scalars supported by the LAPACK banded projection solver.
    ///
    /// Implemented for `f64` and `Complex64`.
    pub trait ProjectionScalar: BSplineScalar + sealed::Sealed {
        /// Solves one right-hand side in LAPACK general-band storage in place.
        ///
        /// `storage` has `(3 * bandwidth + 1) * n` elements, with the diagonal
        /// at row `2 * bandwidth` in each column. Both buffers are overwritten.
        ///
        /// # Errors
        ///
        /// Returns an error for invalid dimensions, non-finite data, oversized
        /// dimensions, or a failed LAPACK factorization.
        #[doc(hidden)]
        fn solve_banded(
            n: usize,
            bandwidth: usize,
            storage: &mut [Self],
            load: &mut [Self],
        ) -> Result<(), ProjectionError>;
    }

    macro_rules! impl_solver {
        ($scalar:ty, $routine:ident, $name:literal) => {
            impl ProjectionScalar for $scalar {
                fn solve_banded(
                    n: usize,
                    bandwidth: usize,
                    storage: &mut [Self],
                    load: &mut [Self],
                ) -> Result<(), ProjectionError> {
                    let stride = bandwidth
                        .checked_mul(3)
                        .and_then(|v| v.checked_add(1))
                        .ok_or(ProjectionError::SizeOverflow)?;
                    let length = stride.checked_mul(n).ok_or(ProjectionError::SizeOverflow)?;
                    if load.len() != n || storage.len() != length || (n > 0 && bandwidth >= n) {
                        return Err(ProjectionError::InvalidDimensions);
                    }
                    use num_complex::ComplexFloat;
                    if storage
                        .iter()
                        .chain(load.iter())
                        .any(|x| !x.re().is_finite() || !x.im().is_finite())
                    {
                        return Err(ProjectionError::NonFiniteValues);
                    }
                    let n = i32::try_from(n).map_err(|_| ProjectionError::SizeOverflow)?;
                    let bw = i32::try_from(bandwidth).map_err(|_| ProjectionError::SizeOverflow)?;
                    let ld = i32::try_from(stride).map_err(|_| ProjectionError::SizeOverflow)?;
                    if n == 0 {
                        return Ok(());
                    }
                    let mut pivots = vec![0; load.len()];
                    let mut info = 0;
                    // SAFETY: Dimensions fit LAPACK's i32 ABI; storage, pivot and
                    // RHS buffers have the lengths required by GBSV. There is one
                    // RHS and ld = 2*kl + ku + 1 with kl = ku = bandwidth.
                    unsafe {
                        lapack::$routine(
                            n,
                            bw,
                            bw,
                            1,
                            storage,
                            ld,
                            &mut pivots,
                            load,
                            n,
                            &mut info,
                        );
                    }
                    if info != 0 {
                        return Err(ProjectionError::Lapack {
                            routine: $name,
                            info,
                        });
                    }
                    if load
                        .iter()
                        .any(|x| !x.re().is_finite() || !x.im().is_finite())
                    {
                        return Err(ProjectionError::NonFiniteValues);
                    }
                    Ok(())
                }
            }
        };
    }
    impl_solver!(f64, dgbsv, "DGBSV");
    impl_solver!(num_complex::Complex64, zgbsv, "ZGBSV");
}

#[cfg(feature = "projection")]
pub use projection::ProjectionScalar;
