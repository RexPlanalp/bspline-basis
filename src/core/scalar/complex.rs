use super::scalar::BSplineScalar;

use num_complex::Complex64;

impl BSplineScalar for Complex64 {
    fn from_usize(i: usize) -> Self {
        Complex64::from(i as f64)
    }

    fn from_f64(f: f64) -> Self {
        Complex64::from(f)
    }

    fn real(self) -> f64 {
        self.re
    }

    fn imag(self) -> f64 {
        self.im
    }

    fn conj(self) -> Self {
        Complex64::conj(&self)
    }

    fn mag(self) -> f64 {
        self.norm()
    }
}