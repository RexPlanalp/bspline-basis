use bspline_basis::{BSplineBasis, Ecs};
use std::{error::Error, f64::consts::FRAC_PI_4};

fn main() -> Result<(), Box<dyn Error>> {
    let n_basis = 30;
    let order = 7;
    let (start, end) = (0.0, 10.0);
    let r0 = 5.0;
    let eta = FRAC_PI_4;
    let n_samples = 1_001;

    let basis = BSplineBasis::<Ecs>::builder()
        .n_basis(n_basis)
        .order(order)
        .start(start)
        .end(end)
        .r0(r0)
        .eta(eta)
        .build()
        .expect("demo parameters should produce a valid ECS basis");
    basis.dump("output/basis.npz", n_samples)?;

    println!("Wrote {n_samples} samples of {n_basis} complex basis functions to output/basis.npz");
    Ok(())
}
