mod evaluation;
mod integration;
mod knots;
mod matrix;
mod scalar;

pub(crate) use evaluation::{b, db};
pub(crate) use integration::{GL_QUADRATURE, integrate};
pub(crate) use knots::{build_linear_knots, snap};
pub use matrix::BandMatrix;
pub use scalar::BSplineScalar;
