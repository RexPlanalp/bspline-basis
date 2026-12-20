//! Error types for B-spline basis construction and coordinate transformations.

use thiserror::Error;

/// An error produced by the B-spline basis library.
#[derive(Debug, Error)]
pub enum Error {
    /// A sharp exterior complex scaling transformation could not be constructed.
    #[error(transparent)]
    SharpEcs(#[from] SharpEcsError),

    /// A knot vector could not be constructed.
    #[error(transparent)]
    KnotVector(#[from] KnotVectorError),
}

/// Invalid parameters for a sharp exterior complex scaling transformation.
#[derive(Debug, Error)]
pub enum SharpEcsError {
    /// The cutoff coordinate is not finite.
    #[error("Invalid r0: r0 ({r0}) must be finite")]
    InvalidR0 {
        /// The rejected cutoff coordinate.
        r0: f64,
    },

    /// The rotation angle is not finite or lies outside `(0, π/2]` radians.
    #[error("Inalid eta: eta ({eta}) must be finite and between 0 and pi/2 radians.")]
    InvalidEta {
        /// The rejected rotation angle, in radians.
        eta: f64,
    },
}

/// Invalid parameters supplied when constructing a knot vector.
#[derive(Debug, Error)]
pub enum KnotVectorError {
    /// The bounds are not finite or the start is not less than the end.
    #[error(
        "Invalid knot range: start ({start}) must be less than end ({end}) and both non-infinite"
    )]
    InvalidKnotRange {
        /// The rejected start coordinate.
        start: f64,
        /// The rejected end coordinate.
        end: f64,
    },

    /// The knot count is less than twice the endpoint multiplicity.
    #[error("Invalid Knot Count: n_knots ({n_knots}) must be greater than 2*multiplicity ({})", 2 * multiplicity)]
    InvalidKnotCount {
        /// The requested total number of knots, including repeated endpoints.
        n_knots: usize,
        /// The requested multiplicity at each endpoint.
        multiplicity: usize,
    },

    /// The endpoint multiplicity is zero.
    #[error("INvalid multiplicity: multiplicity ({multiplicity}) must be greater than zero")]
    InvalidMultiplicity {
        /// The rejected endpoint multiplicity.
        multiplicity: usize,
    },
}

/// Invalid parameters supplied when constructing a B-spline basis.
#[derive(Debug, Error)]
pub enum BSplineBasisError {
    /// The knot count does not equal the basis count plus the order.
    #[error("Invalid n_basis ({n_basis}) and order ({order}) for given knot vector")]
    InvalidBasis {
        /// The requested number of basis functions.
        n_basis: usize,
        /// The requested spline order (polynomial degree plus one).
        order: usize,
    },
}

/// Invalid parameters supplied when constructing a quadrature rule.
#[derive(Debug, Error)]
pub enum QuadratureError {
    /// The requested Gauss-Legendre point count is zero.
    #[error("Invalid Gauss-Legendre quadrature order ({quad_order}): must be positive")]
    InvalidQuadOrder {
        /// The rejected number of quadrature points per knot span.
        quad_order: usize,
    },
}

/// A failure while constructing or solving a function projection.
#[cfg(feature = "projection")]
#[derive(Debug, Error)]
pub enum ProjectionError {
    /// Matrix or buffer dimensions are incompatible.
    #[error("Invalid projection matrix or buffer dimensions")]
    InvalidDimensions,
    /// Matrix storage exceeds the supported integer or allocation dimensions.
    #[error("Projection dimensions exceed LAPACK limits")]
    SizeOverflow,
    /// The matrix, load vector, or solution contains a non-finite value.
    #[error("Projection contains non-finite values")]
    NonFiniteValues,
    /// LAPACK reported a singular factor or an invalid argument.
    #[error("LAPACK {routine} failed with INFO={info}")]
    Lapack {
        /// The routine that reported the failure.
        routine: &'static str,
        /// Positive for a singular factor, negative for an invalid argument.
        info: i32,
    },
}
