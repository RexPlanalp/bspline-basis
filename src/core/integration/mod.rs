use crate::{core::BSplineScalar};
use std::cmp::{min, max};

#[allow(dead_code)]
pub fn integrate<S, F>(
    i: usize,
    j: usize,
    knots: &[S],
    degree: usize,
    roots: &[f64],
    weights: &[f64],
    integrand: F,
) -> S
where
    S: BSplineScalar,
    F: Fn(usize, usize, S, &[S], usize) -> S,
{
    let mut result = S::zero();

    let half = S::from_f64(0.5);

    let (lower, upper) = (min(i,j), max(i,j));

    // can redefine lower to be max(max(i,j), degree)
    // and upper = min(min(i,j) + degree, knots.len() - degree - 2)
    // to avoid if a== b branch
    for k in lower..=upper + degree {
        let (a, b) = (knots[k], knots[k + 1]);

        if a == b {
            continue;
        }

        let half_b_minus_a = half * (b - a);
        let half_b_plus_a = half * (b + a);

        for (r, w) in roots.iter().zip(weights.iter()) {
            let r = S::from_f64(*r);
            let w = S::from_f64(*w) * half_b_minus_a;

            let x = half_b_minus_a * r + half_b_plus_a;

            result = result + w * integrand(i, j, x, knots, degree);
        }
    }

    result
}