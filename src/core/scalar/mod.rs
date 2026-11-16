use num_complex::ComplexFloat;

pub trait BSplineScalar: ComplexFloat<Real = f64> + From<f64> {}

impl<T> BSplineScalar for T
where
    T: ComplexFloat<Real = f64> + From<f64>,
{}


#[cfg(test)]
mod tests;
