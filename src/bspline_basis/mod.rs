use num_complex::Complex64;

use crate::{BSplineScalar, KnotVector};

#[derive(Debug)]
pub struct BSplineBasis<S>
where
    S: BSplineScalar,
{
    n_basis: usize,
    order: usize,
    knot_vector: KnotVector<S>,
}

impl<S> BSplineBasis<S>
where
    S: BSplineScalar,
{
    pub fn n_basis(&self) -> usize {
        self.n_basis
    }

    pub fn order(&self) -> usize {
        self.order
    }

    pub fn degree(&self) -> usize {
        self.order - 1
    }

    pub fn knots(&self) -> &[S] {
        self.knot_vector.as_slice()
    }

    fn validate(order: usize) -> Result<(), BSplineBasisError> {
        if order < 1 {
            return Err(BSplineBasisError::InvalidOrder { order });
        }
        Ok(())
    }
}

impl BSplineBasis<f64> {
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector = KnotVector::<f64>::new(start, end, n_basis + order, order - 1)?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

impl BSplineBasis<Complex64> {
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
        r0: f64,
        eta: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector =
            KnotVector::<Complex64>::new(start, end, n_basis + order, order - 1, r0, eta)?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

mod error;
pub use error::BSplineBasisError;
#[cfg(test)]
mod tests;
