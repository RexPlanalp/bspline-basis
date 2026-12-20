//! Demonstrates working with a real B-spline basis.
//!
//! Run with `cargo run --example real_basis`.

use bspline_basis::{
    BSplineBasis, KnotVector,
    knot_vector::{Identity, KnotVectorSpacing},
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
        .transform(Identity::new())
        .build()?;

    println!("{:?}", knots.as_slice());

    let basis = BSplineBasis::new(n_basis, order, knots)?;

    println!("{}", basis.b(15, 5.0));

    Ok(())
}
