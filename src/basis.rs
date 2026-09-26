use crate::KnotVector;
use crate::knot_vector::{Ecs, Identity, Transformation};
#[derive(Debug)]
pub struct BSplineBasis<T>
where
    T: Transformation,
{
    n_basis: usize,
    order: usize,
    knot_vector: KnotVector<T>,
}

impl<T> BSplineBasis<T>
where
    T: Transformation,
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

    pub fn knots(&self) -> &[T::Output] {
        self.knot_vector.as_slice()
    }

    fn validate(order: usize) -> Result<(), BSplineBasisError> {
        if order < 1 {
            return Err(BSplineBasisError::InvalidOrder { order });
        }
        Ok(())
    }

    pub fn b(&self, i: usize, x: f64) -> T::Output {
        crate::core::evaluation::b(i, self.knot_vector.map(x), self.knots(), self.degree())
    }

    pub fn db(&self, i: usize, x: f64) -> T::Output {
        crate::core::evaluation::db(i, self.knot_vector.map(x), self.knots(), self.degree())
    }
}

impl BSplineBasis<Identity> {
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector = KnotVector::<Identity>::new(start, end, n_basis + order, order - 1)?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

impl BSplineBasis<Ecs> {
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
        r0: f64,
        eta: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector = KnotVector::<Ecs>::new(start, end, n_basis + order, order - 1, r0, eta)?;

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
