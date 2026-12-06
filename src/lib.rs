mod basis;
mod core;
mod knot_vector;

pub use basis::{BSplineBasis, BSplineBasisError};
pub use core::{BSplineScalar, BandMatrix};
#[cfg(feature = "projection")]
pub use core::{ProjectionError, ProjectionScalar};
pub use knot_vector::{Ecs, EcsError, Identity, KnotVector, KnotVectorError, Transformation};
