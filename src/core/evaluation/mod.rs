use crate::{core::BSplineScalar};

pub fn bspline_values<S>(i: usize, x: S, knots: &[S], degree: usize) -> (S, S)
where
    S: BSplineScalar,
{
    static MAX_DEGREE: usize = 12;
    let mut bspline_values = [S::zero(); MAX_DEGREE + 1];

    for idx in 0..=degree {
        if knots[i + idx].re() <= x.re() && x.re() < knots[i + idx + 1].re() {
            bspline_values[idx] = S::one();
        }
    }

    let mut current_degree = 1;
    while current_degree < degree {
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

    (bspline_values[0], bspline_values[1])
}

pub fn b<S>(i: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    if degree == 0 {
        if knots[i].re() <= x.re() && x.re() < knots[i + 1].re() {
            return S::one();
        } else {
            return S::zero();
        }
    }

    if x.re() < knots[i].re() || knots[i + degree + 1].re() <= x.re() {
        return S::zero();
    }

    let bspline_values = bspline_values(i, x, knots, degree);

    let denominator1 = knots[i + degree] - knots[i];

    let term1 = if denominator1 != S::zero() {
        (x - knots[i]) / denominator1 * bspline_values.0
    } else {
        S::zero()
    };

    let denominator2 = knots[i + degree + 1] - knots[i + 1];

    let term2 = if denominator2 != S::zero() {
        (knots[i + degree + 1] - x) / (denominator2) * bspline_values.1
    } else {
        S::zero()
    };

    term1 + term2
}

pub fn db<S>(i: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    if degree == 0 {
        return S::zero();
    }

    if x.re() < knots[i].re() || knots[i + degree + 1].re() <= x.re() {
        return S::zero();
    }

    let bspline_values = bspline_values(i, x, knots, degree);

    let denom1 = knots[i + degree] - knots[i];
    let denom2 = knots[i + degree + 1] - knots[i + 1];

    let term1 = if denom1 != S::zero() {
        <S as From<f64>>::from(degree as f64) / denom1 * bspline_values.0
    } else {
        S::zero()
    };

    let term2 = if denom2 != S::zero() {
         <S as From<f64>>::from(degree as f64) / denom2 * bspline_values.1
    } else {
        S::zero()
    };

    term1 - term2
}

#[cfg(test)]
mod tests;
