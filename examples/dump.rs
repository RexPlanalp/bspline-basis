use bspline_basis::{BSplineBasis, Identity};
use std::error::Error;

fn main() -> Result<(), Box<dyn Error>> {
    let n_basis = 30;
    let order = 7;
    let (start, end) = (0.0, 10.0);
    let n_samples = 1_001;

    let basis = BSplineBasis::<Identity>::builder()
        .n_basis(n_basis)
        .order(order)
        .start(start)
        .end(end)
        .build()
        .expect("demo parameters should produce a valid real basis");
    basis.dump("output/basis.npz", n_samples)?;

    println!("Wrote {n_samples} samples of {n_basis} real basis functions to output/basis.npz");
    Ok(())
}
