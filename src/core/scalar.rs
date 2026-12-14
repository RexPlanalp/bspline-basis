use num_complex::ComplexFloat;
use num_traits::NumCast;

/// A scalar type supported by the B-spline basis library.
///
/// Supports real and complex floating-point arithmetic through
/// the [`ComplexFloat`] trait.
pub trait BSplineScalar: ComplexFloat {}

impl<T: ComplexFloat> BSplineScalar for T {}

#[cfg_attr(
    not(test),
    expect(dead_code, reason = "Awaiting implementation of numerical methods.")
)]
pub(crate) fn scalar<T: ComplexFloat>(value: f64) -> T {
    <T as NumCast>::from(value).expect("Floating-point scalar conversion failed")
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use num_complex::{Complex32, Complex64};

    #[test]
    fn scalar_f32() {
        assert_relative_eq!(scalar::<f32>(2.5), 2.5_f32);
    }

    #[test]
    fn scalar_f64() {
        assert_relative_eq!(scalar::<f64>(2.5), 2.5_f64);
    }

    #[test]
    fn scalar_complex32() {
        assert_eq!(scalar::<Complex32>(2.5), Complex32::new(2.5, 0.0));
    }

    #[test]
    fn scalar_complex64() {
        assert_eq!(scalar::<Complex64>(2.5), Complex64::new(2.5, 0.0));
    }
}
