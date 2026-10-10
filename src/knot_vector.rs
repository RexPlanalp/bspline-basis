use num_complex::Complex64;
#[derive(Debug)]
pub struct KnotVector<T>
where
    T: Transformation,
{
    #[allow(dead_code)]
    knots: Vec<T::Output>,
    transform: T,
    unmapped_bounds: (f64, f64),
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
            unmapped_bounds: (start, end),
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
            return Err(KnotVectorError::InvalidKnotRange { start, end });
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
    pub fn new(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
        r0: f64,
        eta: f64,
    ) -> Result<Self, KnotVectorError> {
        Self::validate_common(start, end, n_knots, multiplicity)?;
        let mut transform = Ecs::new(r0, eta, start, end)?;

        let real_knots = crate::core::build_linear_knots(start, end, n_knots, multiplicity);

        transform.snap_to_knots(&real_knots);

        let knots: Vec<Complex64> = real_knots.iter().map(|x| transform.map(*x)).collect();

        Ok(Self {
            knots,
            transform,
            unmapped_bounds: (start, end),
        })
    }
}

mod error;
mod transform;

pub use error::KnotVectorError;
pub use transform::{Ecs, EcsError, Identity, Transformation};

#[cfg(test)]
mod tests;
