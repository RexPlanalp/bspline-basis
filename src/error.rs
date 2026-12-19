//! Error types for B-spline basis construction and coordinate transformations.

use thiserror::Error;

/// An error produced by the B-spline basis library.
#[derive(Debug, Error)]
pub enum Error {
    /// A sharp exterior complex scaling transformation could not be constructed.
    #[error(transparent)]
    SharpEcs(#[from] SharpEcsError),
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
