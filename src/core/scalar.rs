use num_complex::ComplexFloat;
use num_traits::AsPrimitive;

/// A scalar type supported by the B-spline basis library.
///
/// Supports real and complex floating-point arithmetic through
/// the [`ComplexFloat`] trait.
pub trait BSplineScalar: ComplexFloat<Real = f64> + From<f64> {}

impl<T> BSplineScalar for T where T: ComplexFloat<Real = f64> + From<f64> {}

#[cfg_attr(
    not(test),
    expect(dead_code, reason = "Awaiting implementation of numerical methods.")
)]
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
