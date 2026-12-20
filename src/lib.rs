//! A generic B-spline basis library for scientific computing,
//! supporting real and complex floating point arithmetic.

pub mod basis;
pub mod error;
pub mod knot_vector;
pub mod quadrature;

pub(crate) mod core;

pub use basis::BSplineBasis;
pub use core::scalar::BSplineScalar;
pub use knot_vector::{Identity, KnotVector, KnotVectorSpacing, SharpEcs, Transformation};
pub use quadrature::GaussLegendre;

#[cfg(feature = "projection")]
pub use core::scalar::ProjectionScalar;
