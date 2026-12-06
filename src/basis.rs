use crate::KnotVector;
use crate::knot_vector::{Ecs, Identity, Transformation};
use bon::bon;

#[cfg(feature = "dump")]
use ndarray::{Array1, Array2};
#[cfg(feature = "dump")]
use ndarray_npy::NpzWriter;
#[cfg(feature = "dump")]
use std::{
    fs::{self, File},
    path::Path,
};

#[derive(Debug)]
pub struct BSplineBasis<T>
where
    T: Transformation,
{
    n_basis: usize,
    order: usize,
    knot_vector: KnotVector<T>,
}

impl<T> BSplineBasis<T>
where
    T: Transformation,
{
    pub fn n_basis(&self) -> usize {
        self.n_basis
    }

    pub fn order(&self) -> usize {
        self.order
    }

    pub fn degree(&self) -> usize {
        self.order - 1
    }

    pub fn knots(&self) -> &[T::Output] {
        self.knot_vector.as_slice()
    }

    fn validate(order: usize) -> Result<(), BSplineBasisError> {
        if !(1..=13).contains(&order) {
            return Err(BSplineBasisError::InvalidOrder { order });
        }
        Ok(())
    }

    pub fn b(&self, i: usize, x: f64) -> T::Output {
        crate::core::b(i, self.knot_vector.map(x), self.knots(), self.degree())
    }

    pub fn db(&self, i: usize, x: f64) -> T::Output {
        crate::core::db(i, self.knot_vector.map(x), self.knots(), self.degree())
    }
    #[cfg(feature = "dump")]
    pub fn dump(
        &self,
        path: impl AsRef<Path>,
        n_samples: usize,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        T::Output: ndarray_npy::WritableElement,
    {
        let path = path.as_ref();

        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty {
                fs::create_dir_all(parent)?;
            }
        }

        let path = output_dir.join("basis.npz");
        let mut npz = NpzWriter::new(File::create(path)?);

        let (start, end) = self.knot_vector.unmapped_bounds();
        let positions = Array1::<f64>::linspace(start, end, n_samples);

        let mut basis_values = Array2::<T::Output>::zeros((n_samples, self.n_basis));
        let mut d_basis_values = Array2::<T::Output>::zeros((n_samples, self.n_basis));
        for (sample_idx, &x) in positions.iter().enumerate() {
            for i in 0..self.n_basis {
                basis_values[[sample_idx, i]] = self.b(i, x);
                d_basis_values[[sample_idx, i]] = self.db(i, x);
            }
        }

        npz.add_array("positions", &positions)?;
        npz.add_array("basis_values", &basis_values)?;
        npz.add_array("d_basis_values", &d_basis_values)?;
        npz.add_array("knots", &Array1::from_vec(self.knots().to_vec()))?;
        npz.finish()?;

        Ok(())
    }
}

#[bon]
impl BSplineBasis<Identity> {
    #[builder(builder_type = RealBSplineBasisBuilder)]
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector =
            KnotVector::<Identity>::new(start, end, n_basis + order, (order - 1).max(1))?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

#[bon]
impl BSplineBasis<Ecs> {
    #[builder(builder_type = EcsBSplineBasisBuilder, state_mod = ecs_b_spline_basis_builder)]
    pub fn new(
        n_basis: usize,
        order: usize,
        start: f64,
        end: f64,
        r0: f64,
        eta: f64,
    ) -> Result<Self, BSplineBasisError> {
        Self::validate(order)?;

        let knot_vector =
            KnotVector::<Ecs>::new(start, end, n_basis + order, (order - 1).max(1), r0, eta)?;

        Ok(Self {
            n_basis,
            order,
            knot_vector,
        })
    }
}

mod error;
mod integration;
pub use error::BSplineBasisError;
#[cfg(test)]
mod tests;
