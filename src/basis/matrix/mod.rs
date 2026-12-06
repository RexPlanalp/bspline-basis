use crate::core::{BSplineScalar, b, db};

// Used once kinetic matrix assembly is wired up.
#[allow(dead_code)]
fn kinetic_integrand<S>(i: usize, j: usize, x: S, knots: &[S], degree: usize) -> S
where
    S: BSplineScalar,
{
    <S as From<f64>>::from(0.5) * db(i, x, knots, degree) * db(j, x, knots, degree)
}

#[allow(dead_code)]
fn potential_integrand<S, V>(potential: V) -> impl Fn(usize, usize, S, &[S], usize) -> S
where
    S: BSplineScalar,
    V: Fn(S) -> S,
{
    move |i, j, x, knots, degree| {
        b(i, x, knots, degree) * potential(x) * b(j, x, knots, degree)
    }
}


fn overlap_integrand<S>(i: usize, j: usize, x: S, knots: &[S], degree: usize) -> S 
where 
    S: BSplineScalar,
{
    b(i, x, knots, degree) * b(j, x, knots, degree)
}
