use crate::core::{GL_QUADRATURE, b, integrate};
use crate::{BSplineBasis, ProjectionError, ProjectionScalar, Transformation};

impl<T> BSplineBasis<T>
where
    T: Transformation,
    T::Output: ProjectionScalar,
{
    pub fn project<F>(&self, function: F) -> Result<Vec<T::Output>, ProjectionError>
    where
        F: Fn(T::Output) -> T::Output,
    {
        self.project_with_quadrature(function, GL_QUADRATURE.len())
    }

    pub fn project_with_quadrature<F>(
        &self,
        function: F,
        quadrature_points: usize,
    ) -> Result<Vec<T::Output>, ProjectionError>
    where
        F: Fn(T::Output) -> T::Output,
    {
        if !(1..=GL_QUADRATURE.len()).contains(&quadrature_points) {
            return Err(ProjectionError::InvalidQuadraturePoints {
                points: quadrature_points,
            });
        }
        let (roots, weights) = GL_QUADRATURE[quadrature_points - 1];
        let mut load = Vec::with_capacity(self.n_basis());
        for i in 0..self.n_basis() {
            load.push(integrate(
                i,
                i,
                self.knots(),
                self.degree(),
                roots,
                weights,
                |i, _, x, knots, degree| b(i, x, knots, degree) * function(x),
            ));
        }
        T::Output::solve_overlap(&self.overlap(), load)
    }
}

#[cfg(test)]
mod tests;
