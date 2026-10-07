use crate::KnotVectorError;
use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub enum BSplineBasisError {
    InvalidOrder { order: usize },

    KnotVector(KnotVectorError),
}

impl From<KnotVectorError> for BSplineBasisError {
    fn from(error: KnotVectorError) -> Self {
        Self::KnotVector(error)
    }
}

impl fmt::Display for BSplineBasisError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
           BSplineBasisError::InvalidOrder { order } => {
                write!(f, "Invalid order: ")
           },
           BSplineBasisError::KnotVector(error) => {
                write!(f, "{error}")
           }
        }
    }
}
