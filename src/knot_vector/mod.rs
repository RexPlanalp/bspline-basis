use crate::BSplineScalar;
use num_complex::Complex64;
use std::f64::consts::PI;
#[derive(Debug)]
pub struct KnotVector<S>
where
    S: BSplineScalar,
{
    #[allow(dead_code)]
    knots: Vec<S>,
}

impl KnotVector<f64> {
    pub fn new(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
    ) -> Result<Self, KnotVectorError> {
        Self::validate_common(start, end, n_knots, multiplicity)?;

        let knots = crate::core::knots::build_linear_knots(start, end, n_knots, multiplicity);

        Ok(Self { knots })
    }
}

impl<S: BSplineScalar> KnotVector<S> {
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

    pub fn as_slice(&self) -> &[S] {
        self.knots.as_slice()
    }
}

impl KnotVector<Complex64> {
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

        let real_knots = crate::core::knots::build_linear_knots(start, end, n_knots, multiplicity);

        let snapped_r0 = crate::core::knots::snap_r0(&real_knots, r0);

        let knots: Vec<Complex64> = real_knots
            .iter()
            .map(|x| crate::core::knots::ecs_x(*x, snapped_r0, eta))
            .collect();

        Ok(Self { knots })
    }
}

mod error;

pub use error::KnotVectorError;

#[cfg(test)]
mod tests;
