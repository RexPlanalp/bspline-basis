use crate::core::BSplineScalar;
use num_complex::Complex64;
use std::f64::consts::FRAC_PI_2;
use std::fmt::{self, Debug};
pub trait Transformation {
    type Output: BSplineScalar + Debug;

    fn map(&self, x: f64) -> Self::Output;
}
#[derive(Debug)]
pub struct Identity;
#[derive(Debug)]
pub struct Ecs {
    r0: f64,
    eta: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum EcsError {
    InvalidRange { start: f64, end: f64 },
    InvalidR0 { r0: f64, start: f64, end: f64 },
    InvalidEta { eta: f64 },
}

impl fmt::Display for EcsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidRange { start, end } => write!(
                f,
                "Invalid ECS range: start ({start}) must be less than end ({end}) and both must be finite."
            ),
            Self::InvalidR0 { r0, start, end } => write!(
                f,
                "Invalid R0: r0 ({r0}) must be finite and within [{start}, {end}]."
            ),
            Self::InvalidEta { eta } => write!(
                f,
                "Invalid eta: eta ({eta}) must be finite and strictly between 0 and pi/2 radians."
            ),
        }
    }
}

impl std::error::Error for EcsError {}

impl Ecs {
    pub fn new(r0: f64, eta: f64, start: f64, end: f64) -> Result<Self, EcsError> {
        if !start.is_finite() || !end.is_finite() || start >= end {
            return Err(EcsError::InvalidRange { start, end });
        }
        if !r0.is_finite() || r0 < start || r0 > end {
            return Err(EcsError::InvalidR0 { r0, start, end });
        }
        if !eta.is_finite() || eta <= 0.0 || eta >= FRAC_PI_2 {
            return Err(EcsError::InvalidEta { eta });
        }
        Ok(Self { r0, eta })
    }

    pub fn r0(&self) -> f64 {
        self.r0
    }

    pub fn eta(&self) -> f64 {
        self.eta
    }

    pub(super) fn snap_to_knots(&mut self, knots: &[f64]) {
        self.r0 = crate::core::snap(knots, self.r0);
    }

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
