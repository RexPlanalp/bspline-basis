use super::BSplineBasis;
use crate::Transformation;
use ndarray::{Array1, Array2};
use ndarray_npy::NpzWriter;
use std::{
    fs::{self, File},
    path::Path,
};

impl<T: Transformation> BSplineBasis<T> {
    pub fn dump(
        &self,
        path: impl AsRef<Path>,
        n_samples: usize,
    ) -> Result<(), Box<dyn std::error::Error>>
    where
        T::Output: ndarray_npy::WritableElement,
    {
        let path = path.as_ref();

        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }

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
