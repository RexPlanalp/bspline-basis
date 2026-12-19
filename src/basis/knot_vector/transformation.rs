use std::f64::consts::FRAC_PI_2;

use num_complex::Complex64;

use crate::{BSplineScalar, error::SharpEcsError};

#[cfg_attr(not(test), expect(dead_code))]
trait Transformation {
    type Output: BSplineScalar;

    fn map(&self, x: f64) -> Self::Output;
}

#[cfg_attr(not(test), expect(dead_code))]
pub(super) struct Identity;

impl Identity {
    #[cfg_attr(not(test), expect(dead_code))]
    fn new() -> Self {
        Self
    }
}

impl Transformation for Identity {
    type Output = f64;

    fn map(&self, x: f64) -> Self::Output {
        x
    }
}
#[cfg_attr(not(test), expect(dead_code))]
pub(super) struct SharpEcs {
    r0: f64,
    eta: f64,
    phase: Complex64,
}

impl SharpEcs {
    #[cfg_attr(not(test), expect(dead_code))]
    pub(super) fn new(r0: f64, eta: f64) -> Result<Self, SharpEcsError> {
        if !r0.is_finite() {
            return Err(SharpEcsError::InvalidR0 { r0 });
        }
        if !eta.is_finite() || eta <= 0.0 || eta > FRAC_PI_2 {
            return Err(SharpEcsError::InvalidEta { eta });
        }

        Ok(Self {
            r0,
            eta,
            phase: Complex64::new(0.0, eta).exp(),
        })
    }

    #[cfg_attr(not(test), expect(dead_code))]
    fn ecs_x(&self, x: f64) -> Complex64 {
        if x < self.r0 {
            Complex64::from(x)
        } else {
            self.r0 + (x - self.r0) * self.phase
        }
    }
}

impl Transformation for SharpEcs {
    type Output = Complex64;

    fn map(&self, x: f64) -> Self::Output {
        self.ecs_x(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::f64::consts::FRAC_PI_4;

    fn assert_complex_close(actual: Complex64, expected: Complex64) {
        assert_relative_eq!(
            actual.re,
            expected.re,
            epsilon = 1e-12,
            max_relative = 1e-12
        );
        assert_relative_eq!(
            actual.im,
            expected.im,
            epsilon = 1e-12,
            max_relative = 1e-12
        );
    }

    #[test]
    fn identity_preserves_input_exactly() {
        let identity = Identity::new();
        for x in [-12.5, -0.0, 0.0, 2.5, f64::MIN_POSITIVE, f64::MAX] {
            assert_eq!(identity.map(x).to_bits(), x.to_bits());
        }
    }

    #[test]
    fn ecs_accepts_finite_cutoffs_and_valid_angle_boundaries() {
        for r0 in [-10.0, 0.0, 10.0] {
            for eta in [f64::MIN_POSITIVE, FRAC_PI_4, FRAC_PI_2] {
                let ecs = SharpEcs::new(r0, eta).unwrap();
                assert_eq!(ecs.r0.to_bits(), r0.to_bits());
                assert_eq!(ecs.eta.to_bits(), eta.to_bits());
            }
        }
    }

    #[test]
    fn ecs_rejects_nonfinite_cutoffs() {
        for r0 in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            match SharpEcs::new(r0, FRAC_PI_4) {
                Err(SharpEcsError::InvalidR0 { r0: actual }) => {
                    assert_eq!(actual.to_bits(), r0.to_bits());
                }
                _ => panic!("expected InvalidR0 for {r0}"),
            }
        }
    }

    #[test]
    fn ecs_rejects_invalid_angles() {
        for eta in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -1.0,
            -0.0,
            0.0,
            FRAC_PI_2.next_up(),
        ] {
            match SharpEcs::new(2.0, eta) {
                Err(SharpEcsError::InvalidEta { eta: actual }) => {
                    assert_eq!(actual.to_bits(), eta.to_bits());
                }
                _ => panic!("expected InvalidEta for {eta}"),
            }
        }
    }

    #[test]
    fn ecs_leaves_points_before_cutoff_unchanged() {
        let ecs = SharpEcs::new(2.0, FRAC_PI_4).unwrap();
        for x in [-10.0, 0.0, 1.5] {
            assert_complex_close(ecs.map(x), Complex64::new(x, 0.0));
        }
    }

    #[test]
    fn ecs_fixes_cutoff_and_is_continuous_there() {
        let ecs = SharpEcs::new(2.0, FRAC_PI_4).unwrap();
        let cutoff = Complex64::new(2.0, 0.0);
        assert_complex_close(ecs.map(2.0), cutoff);
        for x in [2.0_f64.next_down(), 2.0_f64.next_up()] {
            assert_complex_close(ecs.map(x), cutoff);
        }
    }

    #[test]
    fn ecs_rotates_about_cutoff_and_preserves_distance() {
        for r0 in [-3.0, 0.0, 2.0] {
            let ecs = SharpEcs::new(r0, FRAC_PI_4).unwrap();
            for distance in [0.25, 1.0, 8.0] {
                let component = distance / 2.0_f64.sqrt();
                let mapped = ecs.map(r0 + distance);
                assert_complex_close(mapped, Complex64::new(r0 + component, component));
                assert_relative_eq!(
                    (mapped - r0).norm(),
                    distance,
                    epsilon = 1e-12,
                    max_relative = 1e-12
                );
            }
        }
    }

    #[test]
    fn ecs_right_angle_produces_vertical_contour() {
        let ecs = SharpEcs::new(2.0, FRAC_PI_2).unwrap();
        assert_complex_close(ecs.map(5.0), Complex64::new(2.0, 3.0));
    }
}
