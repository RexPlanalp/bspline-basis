# Optional function projection

Enable `projection` to add `basis.project(function)` and
`basis.project_with_quadrature(function, points)`. Both return
`Result<Vec<T::Output>, ProjectionError>` in basis-function order.

```toml
bspline-basis = { path = "../bspline-basis", features = ["projection"] }
```

```rust
use bspline_basis::{BSplineBasis, Identity};

let basis = BSplineBasis::<Identity>::builder()
    .n_basis(16).order(4).start(0.0).end(1.0).build()?;
let coefficients = basis.project(|x| x * (1.0 - x))?;
let x = 0.4;
let approximation: f64 = coefficients.iter().enumerate()
    .map(|(i, coefficient)| coefficient * basis.b(i, x))
    .sum();
# Ok::<(), Box<dyn std::error::Error>>(())
```

Projection integrates `r_i = integral B_i(x) f(x) dx` and solves `S c = r`
using the existing overlap matrix. Real `f64` uses LAPACK's positive-definite
band solver `DPBSV`; `Complex64` uses the general complex band solver `ZGBSV`.
The complex overlap and load use no conjugation, matching the existing ECS
matrix convention; this is a contour bilinear projection, not a Hermitian
least-squares projection. The function receives the complex contour coordinate
for ECS. `f32` and `Complex32` are not supported by the current scalar bound.

The default load integration uses 13 Gauss–Legendre points per knot interval.
The explicit variant accepts 1 through 13; the overlap always retains its own
degree-appropriate rule. Highly oscillatory or nonsmooth functions may need
more knots or a different quadrature strategy. This feature does not provide
an adaptive integration error estimate. Functions that do not satisfy the
basis's boundary behavior are approximated in the available space rather than
necessarily reproduced exactly.

The feature links against a system LP64 LAPACK library (32-bit Fortran integers)
named `lapack`. Install the LAPACK development package before building: for
example, `liblapack-dev` on Debian/Ubuntu. LAPACK's backend supplies its BLAS
dependency; the crate makes no direct BLAS calls. Custom installations can be
made visible to the linker using `RUSTFLAGS="-L native=/path/to/libraries"` and,
if necessary, the platform's runtime library search path. The feature does not
download or build a native backend. With `projection` disabled, no LAPACK
dependency or native link flag is enabled.

Native failures return `ProjectionError::Lapack` with the routine and `INFO`
value: a positive value indicates a failed positive-definite factorization
(`DPBSV`) or singular factor (`ZGBSV`); a negative value indicates an invalid
LAPACK argument. Invalid quadrature, incompatible dimensions, oversized LAPACK
dimensions, and non-finite data are also reported as errors.
