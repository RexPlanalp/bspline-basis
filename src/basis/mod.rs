//! B-spline bases defined by a knot vector, basis count, and order.

use crate::error::BSplineBasisError;
use crate::{KnotVector, Transformation};

/// A B-spline basis with transformed knots and order equal to degree plus one.
pub struct BSplineBasis<T: Transformation> {
    n_basis: usize,
    order: usize,
    knot_vector: KnotVector<T>,
}

impl<T: Transformation> BSplineBasis<T> {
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

    /// Evaluates basis function `i` at the transformed coordinate of `x`.
    ///
    /// `x` is expressed in the original, unmapped domain. Knot intervals are
    /// half-open, so evaluation at the final knot returns zero.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.n_basis()` or the order is zero.
    pub fn b(&self, i: usize, x: f64) -> T::Output {
        crate::core::evaluation::b(i, self.knot_vector.map(x), self.knots(), self.degree())
    }

    /// Evaluates the first derivative of basis function `i` at the transformed
    /// coordinate of `x`.
    ///
    /// `x` is expressed in the original, unmapped domain. The derivative is with
    /// respect to the transformed coordinate; no transformation chain-rule
    /// factor is applied. Degree-zero basis functions have zero derivative.
    ///
    /// # Panics
    ///
    /// Panics if the order is zero. An out-of-range basis index may also panic.
    pub fn db(&self, i: usize, x: f64) -> T::Output {
        crate::core::evaluation::db(i, self.knot_vector.map(x), self.knots(), self.degree())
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
    fn validate(
        n_basis: usize,
        order: usize,
        knots: &[T::Output],
    ) -> Result<(), BSplineBasisError> {
        if knots.len() != n_basis + order {
            return Err(BSplineBasisError::InvalidBasis { n_basis, order });
        }

        Ok(())
    }
}
