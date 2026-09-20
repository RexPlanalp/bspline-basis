use super::scalar::BSplineScalar;

impl BSplineScalar for f64 {
    fn from_usize(i: usize) -> Self {
        i as f64
    }

    fn from_f64(f: f64) -> Self {
        f
    }

    fn real(self) -> f64 {
        self
    }

    fn imag(self) -> f64 {
        0.0
    }

    fn conj(self) -> Self {
        self
    }

    fn mag(self) -> Self {
        self.abs()
    }
}