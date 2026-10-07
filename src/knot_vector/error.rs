use std::fmt;

use crate::KnotVectorError::InvalidKnotRange;

#[derive(Debug, Clone, PartialEq)]
pub enum KnotVectorError {
    InvalidKnotRange { start: f64, end: f64 },

    TooFewKnots { n_knots: usize, multiplicity: usize },

    InvalidMultiplicity { multiplicity: usize },

    InvalidR0 { r0: f64, start: f64, end: f64 },

    InvalidEta { eta: f64 },
}

impl fmt::Display for KnotVectorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            KnotVectorError::InvalidKnotRange { start, end } => {
                write!(f, "Invalid not range: start ({start}) must be less than end ({end} and both non-infinite.")
            },
            KnotVectorError::TooFewKnots { n_knots, multiplicity } => {
                let twice_multiplicity = 2*multiplicity;
                write!(f, "Too few knots: n_knots ({n_knots}) must be greater that 2*multiplicity ({twice_multiplicity}).")
            },
            KnotVectorError::InvalidMultiplicity { multiplicity } => {
                write!(f, "Invalid multiplicity: multiplicity ({multiplicity}) must be greater than zero.")
            },
            KnotVectorError::InvalidR0 { r0,start, end } => {
                write!(f, "Invalid R0: R0 ({r0}) must be between start ({start}) and end ({end}) and finite.")
            },
            KnotVectorError::InvalidEta { eta } => {
                write!(f, "Invalid Eta: eta ({eta}) must be between 0° and 90°.")
            }
        }
    }
}

impl std::error::Error for KnotVectorError {}
