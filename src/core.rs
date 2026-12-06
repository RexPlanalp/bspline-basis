mod evaluation;
mod integration;
mod knots;
mod scalar;

pub(crate) use evaluation::{b, db};
pub(crate) use knots::{build_linear_knots, snap};
pub use scalar::BSplineScalar;
