use super::EcsError;
use thiserror::Error;

#[derive(Debug, Error, PartialEq)]
pub enum KnotVectorError {
    #[error(
        "Invalid not range: start ({start}) must be less than end ({end} and both non-infinite."
    )]
    InvalidKnotRange { start: f64, end: f64 },

    #[error("Too few knots: n_knots ({n_knots}) must be greater that 2*multiplicity ({}).",
            2 * multiplicity
    )]
    TooFewKnots { n_knots: usize, multiplicity: usize },

    #[error("Invalid multiplicity: multiplicity ({multiplicity}) must be greater than zero.")]
    InvalidMultiplicity { multiplicity: usize },

    #[error(transparent)]
    Ecs(#[from] EcsError),
}
