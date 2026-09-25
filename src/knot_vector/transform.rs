use crate::BSplineScalar;
use num_complex::Complex64;
use std::fmt::Debug;
pub trait Transformation {
    type Output: BSplineScalar + Debug;

    fn map(&self, x: f64) -> Self::Output;
}
#[derive(Debug)]
pub struct Identity;
#[derive(Debug)]
pub struct Ecs {
    pub r0: f64,
    pub eta: f64,
}

impl Transformation for Identity {
    type Output = f64;

    fn map(&self, x: f64) -> Self::Output {
        x
    }
}

impl Transformation for Ecs {
    type Output = Complex64;

    fn map(&self, x: f64) -> Self::Output {
        crate::core::knots::ecs_x(x, self.r0, self.eta)
    }
}
