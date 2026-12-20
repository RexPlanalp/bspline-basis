//! Demonstrates working with a B-spline basis using sharp exterior complex scaling.
//!
//! Run with `cargo run --example sharpecs_basis --features dumping,projection`.

use std::f64::consts::FRAC_PI_4;

use bspline_basis::{BSplineBasis, GaussLegendre, KnotVector, KnotVectorSpacing, SharpEcs};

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

    let basis = BSplineBasis::new(n_basis, order, knots)?;

    let n_samples = 1_001;

    let output = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("target/example-output/sharpecs_basis/basis.npz");

    basis.dump(&output, n_samples)?;

    let quadrature = GaussLegendre::new(7)?;

    basis.kinetic_matrix(&quadrature);
    basis.overlap_matrix(&quadrature);
    basis.potential_matrix(&quadrature, |x| 1.0 / x);

    let function = |z| z * z;
    let coefficients = basis.project(function, &quadrature)?;
    basis.dump_expansion(
        output.with_file_name("expansion.npz"),
        &coefficients,
        function,
        n_samples,
    )?;
    println!(
        "Saved basis and expansion to {}",
        output.parent().unwrap().display()
    );

    Ok(())
}
