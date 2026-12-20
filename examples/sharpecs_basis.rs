//! Demonstrates working with a B-spline basis using sharp exterior complex scaling.
//!
//! Run with `cargo run --example sharpecs_basis`.

use std::f64::consts::FRAC_PI_4;

use bspline_basis::{
    BSplineBasis, KnotVector,
    knot_vector::{KnotVectorSpacing, SharpEcs},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let n_basis = 30_usize;
    let order = 7_usize;

    let knots = KnotVector::builder()
        .start(0.0)
        .end(10.0)
        .n_knots(n_basis + order)
        .multiplicity(order)
        .spacing(KnotVectorSpacing::Linear)
        .transform(SharpEcs::new(5.0, FRAC_PI_4)?)
        .build()?;

    println!("{:?}", knots.as_slice());

    let basis = BSplineBasis::new(n_basis, order, knots)?;

    println!("{}", basis.b(15, 5.0));

    Ok(())
}
