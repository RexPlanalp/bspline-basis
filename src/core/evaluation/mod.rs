use crate::core::BSplineScalar;

#[allow(dead_code)]
pub fn b<S>(i: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    if x.real() < knots[i].real() || knots[i + degree + 1].real() <= x.real() {
        return S::zero();
    }

    let mut bspline_values = vec![S::zero(); degree + 1];

    for idx in 0..=degree {
        if knots[i + idx].real() <= x.real() && x.real() < knots[i + idx + 1].real() {
            bspline_values[idx] = S::one();
        }
    }

    let mut current_degree = 1;
    while current_degree <= degree {
        for idx in 0..=(degree - current_degree) {
            let denominator1 = knots[i + idx + current_degree] - knots[i + idx];

            let term1 = if denominator1 != S::zero() {
                (x - knots[i + idx]) / denominator1 * bspline_values[idx]
            } else {
                S::zero()
            };

            let denominator2 = knots[i + idx + current_degree + 1] - knots[i + idx + 1];

            let term2 = if denominator2 != S::zero() {
                (knots[i + idx + current_degree + 1] - x) / (denominator2) * bspline_values[idx + 1]
            } else {
                S::zero()
            };

            bspline_values[idx] = term1 + term2;
        }

        current_degree += 1;
    }

    bspline_values[0]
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
