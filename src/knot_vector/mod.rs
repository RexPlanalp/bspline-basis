//! Knot vectors and their coordinate transformations.

mod knot_generation;
mod transformation;

use bon::bon;

use crate::error::KnotVectorError;
use knot_generation::{
    apply_multiplicity, exponential_sequence, linear_sequence, parabolic_linear_sequence,
    sineline_sequence,
};
pub use transformation::{Identity, SharpEcs, Transformation};
/// A knot vector storing mapped coordinates and the original domain bounds.
///
/// The transformation type determines whether mapped coordinates are real or complex.
pub struct KnotVector<T>
where
    T: Transformation,
{
    mapped_knots: Vec<T::Output>,
    domain: (f64, f64),
    transform: T,
}

/// Spacing of the real coordinates before endpoint repetition and transformation.
#[derive(Clone, Copy, Debug)]
pub enum KnotVectorSpacing {
    /// Uniform spacing.
    Linear,
    /// Quadratic spacing near the start followed by linear spacing.
    QuadraticLinear {
        /// Requested transition coordinate, adjusted to preserve derivative continuity.
        r0: f64,
    },
    /// Exponential spacing; zero gamma produces uniform spacing.
    Exponential {
        /// Finite exponential shape parameter.
        gamma: f64,
    },
    /// Sinusoidal spacing with a power-law parameterization.
    Sinusoidal {
        /// Finite, positive power applied before the sine mapping.
        alpha: f64,
    },
}

#[bon]
impl<T: Transformation> KnotVector<T> {
    /// Generates a real knot sequence with the selected spacing and maps it
    /// through the supplied transformation.
    ///
    /// `start` and `end` specify the original, unmapped domain. `spacing`
    /// controls the distribution of points before transformation, and
    /// `transform` is prepared against the generated real knots before mapping
    /// and stored for subsequent calls to [`Self::map`]. Sharp ECS preparation
    /// snaps its cutoff to the nearest generated knot, including endpoints.
    ///
    /// The generated sequence contains `n_knots - 2 * (multiplicity - 1)`
    /// distinct points including both endpoints, before endpoint repetition.
    /// Each endpoint is repeated `multiplicity` times, yielding `n_knots` stored knots.
    ///
    /// # Errors
    ///
    /// Returns [`KnotVectorError::InvalidKnotRange`] if either bound is not
    /// finite or `start >= end`, [`KnotVectorError::InvalidMultiplicity`] if
    /// `multiplicity` is zero, or [`KnotVectorError::InvalidKnotCount`] if
    /// `n_knots < 2 * multiplicity`.
    ///
    /// # Panics
    ///
    /// Panics for quadratic-linear spacing if fewer than three points would
    /// be generated or its transition coordinate is not finite and strictly
    /// inside the domain. Panics for exponential spacing if `gamma` is not
    /// finite or `exp(gamma) - 1` overflows, and for sinusoidal spacing if
    /// `alpha` is not finite and positive. Integer overflow in the knot-count
    /// arithmetic can also panic when overflow checks are enabled.

    #[builder]
    pub fn new(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
        spacing: KnotVectorSpacing,
        mut transform: T,
    ) -> Result<Self, KnotVectorError> {
        Self::validate_common(start, end, n_knots, multiplicity)?;

        let n_internal_knots = n_knots - 2 * (multiplicity - 1);

        let real_knots = match spacing {
            KnotVectorSpacing::Linear => linear_sequence(start, end, n_internal_knots),
            KnotVectorSpacing::QuadraticLinear { r0 } => {
                parabolic_linear_sequence(start, end, n_internal_knots, r0)
            }
            KnotVectorSpacing::Exponential { gamma } => {
                exponential_sequence(start, end, n_internal_knots, gamma)
            }
            KnotVectorSpacing::Sinusoidal { alpha } => {
                sineline_sequence(start, end, n_internal_knots, alpha)
            }
        };

        let real_knots = apply_multiplicity(&real_knots, multiplicity);
        transform.prepare(&real_knots);
        let mapped_knots = real_knots.iter().map(|&x| transform.map(x)).collect();

        Ok(Self {
            mapped_knots,
            domain: (start, end),
            transform,
        })
    }

    fn validate_common(
        start: f64,
        end: f64,
        n_knots: usize,
        multiplicity: usize,
    ) -> Result<(), KnotVectorError> {
        if start >= end || !start.is_finite() || !end.is_finite() {
            return Err(KnotVectorError::InvalidKnotRange { start, end });
        }
        if multiplicity == 0 {
            return Err(KnotVectorError::InvalidMultiplicity { multiplicity });
        }
        if n_knots < 2 * multiplicity {
            return Err(KnotVectorError::InvalidKnotCount {
                n_knots,
                multiplicity,
            });
        }
        Ok(())
    }

    /// Returns the knot coordinates after applying the transformation.
    pub fn as_slice(&self) -> &[T::Output] {
        self.mapped_knots.as_slice()
    }

    /// Maps an original domain coordinate using this knot vector's transformation.
    pub fn map(&self, x: f64) -> T::Output {
        self.transform.map(x)
    }

    /// Returns the original, unmapped domain bounds as `(start, end)`.
    pub fn domain(&self) -> (f64, f64) {
        self.domain
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::f64::consts::FRAC_PI_4;

    #[test]
    fn identity_preparation_preserves_knots() {
        let knots = KnotVector::builder()
            .start(0.0)
            .end(4.0)
            .n_knots(5)
            .multiplicity(1)
            .spacing(KnotVectorSpacing::Linear)
            .transform(Identity)
            .build()
            .unwrap();
        assert_relative_eq!(
            knots.as_slice(),
            &[0.0, 1.0, 2.0, 3.0, 4.0][..],
            epsilon = 1e-12
        );
    }

    #[test]
    fn sharp_ecs_is_prepared_before_mapping_and_stored_for_later_maps() {
        let transform = SharpEcs::new(1.6, FRAC_PI_4).unwrap();
        let knots = KnotVector::builder()
            .start(0.0)
            .end(4.0)
            .n_knots(5)
            .multiplicity(1)
            .spacing(KnotVectorSpacing::Linear)
            .transform(transform)
            .build()
            .unwrap();
        for (index, expected) in [0.0, 1.0, 2.0].into_iter().enumerate() {
            assert_relative_eq!(knots.as_slice()[index].re, expected, epsilon = 1e-12);
            assert_relative_eq!(knots.as_slice()[index].im, 0.0, epsilon = 1e-12);
        }
        let component = 1.0 / 2.0_f64.sqrt();
        for actual in [knots.as_slice()[3], knots.map(3.0)] {
            assert_relative_eq!(actual.re, 2.0 + component, epsilon = 1e-12);
            assert_relative_eq!(actual.im, component, epsilon = 1e-12);
        }
    }
}
