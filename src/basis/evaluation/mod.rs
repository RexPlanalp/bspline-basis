use super::BSplineBasis;
use crate::Transformation;

impl<T: Transformation> BSplineBasis<T> {
    pub fn b(&self, i: usize, x: f64) -> T::Output {
        crate::core::b(i, self.knot_vector.map(x), self.knots(), self.degree())
    }

    pub fn db(&self, i: usize, x: f64) -> T::Output {
        crate::core::db(i, self.knot_vector.map(x), self.knots(), self.degree())
    }
}
