use num_complex::Complex64;
use std::f64::consts::PI;
#[derive(Debug)]
pub struct KnotVector<T>
where
    T: Transformation,
{
    #[allow(dead_code)]
    knots: Vec<T::Output>,
    transform: T,
    unmapped_bounds: (f64, f64)
}

impl KnotVector<Identity> {
    pub fn new(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
    ) -> Result<Self, KnotVectorError> {
        Self::validate_common(start, end, n_knots, multiplicity)?;

        let knots = crate::core::build_linear_knots(start, end, n_knots, multiplicity);

        Ok(Self {
            knots,
            transform: Identity,
            unmapped_bounds: (start, end)
        })
    }
}

impl<T: Transformation> KnotVector<T> {
    fn validate_common(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
    ) -> Result<(), KnotVectorError> {
        if start >= end || !start.is_finite() || !end.is_finite() {
            return Err(KnotVectorError::InvalidKnotRage { start, end });
        }
        if multiplicity == 0 {
            return Err(KnotVectorError::InvalidMultiplicity { multiplicity });
        }
        if n_knots < 2 * multiplicity {
            return Err(KnotVectorError::TooFewKnots {
                n_knots,
                multiplicity,
            });
        }
        Ok(())
    }

    pub fn as_slice(&self) -> &[T::Output] {
        self.knots.as_slice()
    }

    pub fn map(&self, x: f64) -> T::Output {
        self.transform.map(x)
    }

    pub fn unmapped_bounds(&self) -> (f64, f64) {
        self.unmapped_bounds
    }
}

impl KnotVector<Ecs> {
    fn validate_ecs(start: f64, end: f64, r0: f64, eta: f64) -> Result<(), KnotVectorError> {
        if r0 > end || r0 < start || !r0.is_finite() {
            return Err(KnotVectorError::InvalidR0 { r0 });
        }
        if eta <= 0.0 || eta >= PI / 2.0 || !eta.is_finite() {
            return Err(KnotVectorError::InvalidEta { eta });
        }
        Ok(())
    }

    pub fn new(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
        r0: f64,
        eta: f64,
    ) -> Result<Self, KnotVectorError> {
        Self::validate_common(start, end, n_knots, multiplicity)?;
        Self::validate_ecs(start, end, r0, eta)?;

        let real_knots = crate::core::build_linear_knots(start, end, n_knots, multiplicity);

        let r0 = crate::core::snap(&real_knots, r0);

        let transform = Ecs{r0, eta};

        let knots: Vec<Complex64> = real_knots
            .iter()
            .map(|x| transform.map(*x))
            .collect();

        Ok(Self {
            knots,
            transform: Ecs { r0, eta },
            unmapped_bounds: (start, end)
        })
    }
}

mod error;
mod transform;

pub use error::KnotVectorError;
pub use transform::{Ecs, Identity, Transformation};

#[cfg(test)]
mod tests;
