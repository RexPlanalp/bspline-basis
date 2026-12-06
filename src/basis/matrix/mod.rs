use crate::core::{BSplineScalar, GL_QUADRATURE, b, db, integrate};
use crate::{BSplineBasis, BSplineBasisError, BandMatrix, Transformation};

fn kinetic_integrand<S>(i: usize, j: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    <S as From<f64>>::from(0.5) * db(i, x, knots, degree) * db(j, x, knots, degree)
}

fn potential_integrand<S, V>(potential: V) -> impl Fn(usize, usize, S, &[S], usize) -> S
where
    S: BSplineScalar,
    V: Fn(S) -> S,
{
    move |i, j, x, knots, degree| b(i, x, knots, degree) * potential(x) * b(j, x, knots, degree)
}

fn overlap_integrand<S>(i: usize, j: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    b(i, x, knots, degree) * b(j, x, knots, degree)
}

impl<T: Transformation> BSplineBasis<T> {
    fn assemble_matrix<F>(&self, integrand: F, quadrature_points: usize) -> BandMatrix<T::Output>
    where
        F: Fn(usize, usize, T::Output, &[T::Output], usize) -> T::Output,
    {
        let (roots, weights) = GL_QUADRATURE[quadrature_points - 1];
        BandMatrix::from_fn(self.n_basis(), self.degree(), |i, j| {
            integrate(
                i,
                j,
                self.knots(),
                self.degree(),
                roots,
                weights,
                &integrand,
            )
        })
    }

    pub fn kinetic(&self) -> BandMatrix<T::Output> {
        self.assemble_matrix(kinetic_integrand, self.degree().max(1))
    }

    pub fn overlap(&self) -> BandMatrix<T::Output> {
        self.assemble_matrix(overlap_integrand, self.order())
    }

    pub fn potential<V>(&self, potential: V) -> BandMatrix<T::Output>
    where
        V: Fn(T::Output) -> T::Output,
    {
        self.assemble_matrix(potential_integrand(potential), GL_QUADRATURE.len())
    }

    pub fn potential_with_quadrature<V>(
        &self,
        potential: V,
        points: usize,
    ) -> Result<BandMatrix<T::Output>, BSplineBasisError>
    where
        V: Fn(T::Output) -> T::Output,
    {
        if !(1..=GL_QUADRATURE.len()).contains(&points) {
            return Err(BSplineBasisError::InvalidQuadraturePoints { points });
        }
        Ok(self.assemble_matrix(potential_integrand(potential), points))
    }
}

#[cfg(test)]
mod tests;
