mod evaluation;
mod knots;
mod scalar;

pub(crate) use evaluation::{b, db};
pub(crate) use knots::{build_linear_knots, ecs_x, snap_r0};
pub use scalar::BSplineScalar;
