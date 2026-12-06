mod evaluation;
mod integration;
mod knots;
mod matrix;
#[cfg(feature = "projection")]
mod projection;
mod scalar;

pub(crate) use evaluation::{b, db};
pub(crate) use integration::{GL_QUADRATURE, integrate};
pub(crate) use knots::{build_linear_knots, snap};
pub use matrix::BandMatrix;
#[cfg(feature = "projection")]
pub use projection::{ProjectionError, ProjectionScalar};
pub use scalar::BSplineScalar;
