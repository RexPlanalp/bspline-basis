use crate::KnotVectorError;
use thiserror::Error;

#[derive(Debug, Error, PartialEq)]
pub enum BSplineBasisError {
    #[error("Invalid order: {order}")]
    InvalidOrder { order: usize },

    #[error(transparent)]
    KnotVector(#[from] KnotVectorError),
}
