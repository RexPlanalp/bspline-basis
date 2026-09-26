use crate::core::BSplineScalar;

#[allow(dead_code)]
pub fn b<S>(i: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    if degree == 0 {
        return if x.real() >= knots[i].real() && x.real() < knots[i + 1].real() {
            S::one()
        } else {
            S::zero()
        };
    }

    let denom1 = knots[i + degree] - knots[i];
    let denom2 = knots[i + degree + 1] - knots[i + 1];

    let term1 = if denom1 != S::zero() {
        (x - knots[i]) / denom1 * b(i, x, knots, degree - 1)
    } else {
        S::zero()
    };

    let term2 = if denom2 != S::zero() {
        (knots[i + degree + 1] - x) / denom2 * b(i + 1, x, knots, degree - 1)
    } else {
        S::zero()
    };

    term1 + term2
}

#[allow(dead_code)]
pub fn db<S>(i: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    if degree == 0 {
        return S::zero();
    }

    let denom1 = knots[i + degree] - knots[i];
    let denom2 = knots[i + degree + 1] - knots[i + 1];

    let term1 = if denom1 != S::zero() {
        S::from_usize(degree) / denom1 * b(i, x, knots, degree - 1)
    } else {
        S::zero()
    };

    let term2 = if denom2 != S::zero() {
        S::from_usize(degree) / denom2 * b(i + 1, x, knots, degree - 1)
    } else {
        S::zero()
    };

    term1 - term2
}

#[cfg(test)]
mod tests;
