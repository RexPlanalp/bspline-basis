use std::fmt;

use super::EcsError;

#[derive(Debug, Clone, PartialEq)]
pub enum KnotVectorError {
    InvalidKnotRange { start: f64, end: f64 },

    TooFewKnots { n_knots: usize, multiplicity: usize },

    InvalidMultiplicity { multiplicity: usize },

    Ecs(EcsError),
}

impl fmt::Display for KnotVectorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            KnotVectorError::InvalidKnotRange { start, end } => {
                write!(
                    f,
                    "Invalid not range: start ({start}) must be less than end ({end} and both non-infinite."
                )
            }
            KnotVectorError::TooFewKnots {
                n_knots,
                multiplicity,
            } => {
                let twice_multiplicity = 2 * multiplicity;
                write!(
                    f,
                    "Too few knots: n_knots ({n_knots}) must be greater that 2*multiplicity ({twice_multiplicity})."
                )
            }
            KnotVectorError::InvalidMultiplicity { multiplicity } => {
                write!(
                    f,
                    "Invalid multiplicity: multiplicity ({multiplicity}) must be greater than zero."
                )
            }
            KnotVectorError::Ecs(error) => write!(f, "{error}"),
        }
    }
}

impl From<EcsError> for KnotVectorError {
    fn from(error: EcsError) -> Self {
        Self::Ecs(error)
    }
}

impl std::error::Error for KnotVectorError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Ecs(error) => Some(error),
            _ => None,
        }
    }
}
