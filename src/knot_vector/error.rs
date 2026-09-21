#[derive(Debug, Clone, PartialEq)]
pub enum KnotVectorError {
    InvalidKnotRage { start: f64, end: f64 },

    TooFewKnots { n_knots: usize, multiplicity: usize },

    InvalidMultiplicity { multiplicity: usize },

    InvalidR0 { r0: f64 },

    InvalidEta { eta: f64 },
}
