mod scalar;
mod knots;
mod evaluation;

pub use scalar::BSplineScalar;
pub(crate) use knots::{build_linear_knots, ecs_x, snap_r0};
pub(crate) use evaluation::{b, db};
