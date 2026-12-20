//! B-spline bases defined by a knot vector, basis count, and order.

use crate::error::BSplineBasisError;
use crate::{KnotVector, Transformation};

/// A B-spline basis with transformed knots and order equal to degree plus one.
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
    /// Constructs a basis from its number of basis functions, order, and knot vector.
    ///
    /// The knot count includes repetitions and must equal `n_basis + order`.
    ///
    /// # Errors
    ///
    /// Returns [`BSplineBasisError::InvalidBasis`] if the knot count does not
    /// equal `n_basis + order`.
    pub fn new(
        n_basis: usize,
        order: usize,
        knot_vector: KnotVector<T>,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(n_basis, order, knot_vector.as_slice())?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }

    /// Returns the number of basis functions.
    pub fn n_basis(&self) -> usize {
        self.n_basis
    }

    /// Returns the spline order, equal to the polynomial degree plus one.
    pub fn order(&self) -> usize {
        self.order
    }

    /// Returns the polynomial degree, equal to `order - 1`.
    ///
    /// Requires a nonzero order; construction currently checks only the knot count.
    pub fn degree(&self) -> usize {
        self.order - 1
    }

    /// Returns the transformed knots, including repetitions.
    pub fn knots(&self) -> &[T::Output] {
        self.knot_vector.as_slice()
    }

    /// Checks that the knot count, including repetitions, equals `n_basis + order`.
    ///
    /// This does not check that the order is positive or that `n_basis >= order`.
    ///
    /// # Errors
    ///
    /// Returns [`BSplineBasisError::InvalidBasis`] if the knot count does not
    /// equal `n_basis + order`.
    pub fn validate(
        n_basis: usize,
        order: usize,
        knots: &[T::Output],
    ) -> Result<(), BSplineBasisError> {
        if !(knots.len() == n_basis + order) {
            return Err(BSplineBasisError::InvalidBasis { n_basis, order });
        }

        Ok(())
    }
}
