mod evaluation;
mod knots;
mod scalar;
mod integration;

pub(crate) use evaluation::{b, db};
pub(crate) use knots::{build_linear_knots, snap};
pub use scalar::BSplineScalar;
