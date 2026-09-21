use crate::KnotVectorError;

#[derive(Debug, Clone, PartialEq)]
pub enum BSplineBasisError {
    InvalidOrder {
        order: usize
    },
    
    TooFewKnots {
        n_knots: usize,
        order: usize
    },

    KnotVector(KnotVectorError)
}

impl From<KnotVectorError> for BSplineBasisError {
    fn from(error: KnotVectorError) -> Self {
        Self::KnotVector(error)
    }
}