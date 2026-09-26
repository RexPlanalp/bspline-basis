use crate::core::BSplineScalar;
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

impl Ecs {
    pub fn ecs_x(&self, x: f64) -> Complex64 {
        if x < self.r0 {
            Complex64::from(x)
        } else {
            self.r0 + (x - self.r0) * Complex64::new(0.0, self.eta).exp()
        }
    }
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
        self.ecs_x(x)
    }
}
