use crate::KnotVector;
use crate::knot_vector::{Ecs, Identity, Transformation};
use bon::bon;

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
        if !(1..=13).contains(&order) {
            return Err(BSplineBasisError::InvalidOrder { order });
        }
        Ok(())
    }
}

#[bon]
impl BSplineBasis<Identity> {
    #[builder(builder_type = RealBSplineBasisBuilder)]
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector =
            KnotVector::<Identity>::new(start, end, n_basis + order, (order - 1).max(1))?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

#[bon]
impl BSplineBasis<Ecs> {
    #[builder(builder_type = EcsBSplineBasisBuilder, state_mod = ecs_b_spline_basis_builder)]
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
        r0: f64,
        eta: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector =
            KnotVector::<Ecs>::new(start, end, n_basis + order, (order - 1).max(1), r0, eta)?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

#[cfg(feature = "dump")]
mod dump;
mod error;
mod evaluation;
mod matrix;
#[cfg(feature = "projection")]
mod projection;
pub use error::BSplineBasisError;
#[cfg(test)]
mod tests;
