//! A generic B-spline basis library for scientific computing,
//! supporting real and complex floating point arithmetic.

pub mod basis;
pub(crate) mod core;
pub mod error;

pub use core::scalar::BSplineScalar;
