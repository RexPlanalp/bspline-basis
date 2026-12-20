//! Demonstrates working with a real B-spline basis.
//!
//! Run with `cargo run --example real_basis`.

use bspline_basis::{
    BSplineBasis, KnotVector,
    Identity, KnotVectorSpacing, GaussLegendre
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

    let basis = BSplineBasis::new(n_basis, order, knots)?;

    let n_samples = 1_001;

    let output = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("target/example-output/sharpecs_basis/basis.npz");

    basis.dump(output, n_samples)?;

    let quadrature = GaussLegendre::new(7)?;

    basis.kinetic_matrix(&quadrature);
    basis.overlap_matrix(&quadrature);
    basis.potential_matrix(&quadrature, |x| 1.0 / x);

    Ok(())
}
