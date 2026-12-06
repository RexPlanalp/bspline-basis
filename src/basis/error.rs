use crate::KnotVectorError;
use thiserror::Error;

#[derive(Debug, Error, PartialEq)]
pub enum BSplineBasisError {
    #[error("Invalid order: {order}")]
    InvalidOrder { order: usize },

    #[error("Invalid quadrature point count: {points}; expected 1..=13")]
    InvalidQuadraturePoints { points: usize },

    #[error(transparent)]
    KnotVector(#[from] KnotVectorError),
}
