//! Demonstrates working with a real B-spline basis.
//!
//! Run with `cargo run --example real_basis`.

use bspline_basis::{
    KnotVector,
    knot_vector::{Identity, KnotVectorSpacing},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let knots = KnotVector::builder()
        .start(0.0)
        .end(10.0)
        .n_knots(20)
        .multiplicity(4)
        .spacing(KnotVectorSpacing::Linear)
        .transform(Identity::new())
        .build()?;

    println!("{:?}", knots.as_slice());

    Ok(())
}
