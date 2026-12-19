# Split-component knot evaluation experiment

Standalone scratch crate; does not change the library or depend on the legacy
crate. The legacy evaluator informed the half-open support convention and
Cox–de Boor recurrence. No derivatives or span searching are included.

`KnotVector` stores every real component in one `Vec<f64>`. Its imaginary
`Vec<f64>` is empty for real knots, otherwise has one entry per knot, including
zeros in the real region. This is component separation, not a real-prefix /
complex-suffix layout.

Run from the main repository:

```sh
cargo test --manifest-path scratch/split-knots/Cargo.toml
cargo run --release --manifest-path scratch/split-knots/Cargo.toml -- 100
```

The optional argument is the number of query-set repetitions per sample.
Seven samples are collected after warmup; output reports median and min/max
nanoseconds per individual basis-function evaluation. Each point evaluates its
active basis functions, including near repeated endpoints and across the ECS
transition. Degrees 1, 3, 5, and 8 are exercised on 128 spans. ECS starts at 0.5, 0.9, or 0.95 with rotation 0.4 radians, alongside a
fully real case (start=1). Thresholds are used exactly, without snapping to a
knot; query mapping uses the same threshold. Results from a 1,000-round run
are saved in `results.txt`. Knot construction, coordinate mapping, query creation,
and allocation are outside the measured region. Inputs and outputs use
`black_box`.

Three statically dispatched versions share the same recurrence:

- Split component storage, selecting real or complex arithmetic per evaluation.
- Contiguous complex storage with complex arithmetic.
- Contiguous real storage with real arithmetic, for the real scenario only.

The split struct precomputes one boolean per basis function for the selected
fixed degree, checking all degree+2 knots in its support. Each evaluation checks
that flag and the point's imaginary component, then runs the shared iterative
kernel with either f64 or Complex64 arithmetic. Real results are converted to
Complex64 at the end. Supports crossing the ECS transition use complex arithmetic,
even at real evaluation points. Changing degree requires rebuilding the flags.
Flag construction is outside timing; flag lookup and dispatch are timed. Rust's
Vec<bool> uses one byte per flag; this metadata is reported separately from the
component payload. All three versions use bottom-up, in-place Cox-de Boor with
fixed stack scratch space; none uses recursion.

Tests check an independently known cubic value, agreement across layouts,
partition of unity, and support rejection for degrees 0 through 12 (selected
values), with real and ECS contours.

This is a small, cache-resident microbenchmark, not a prediction for full matrix
assembly or large knot vectors. Timings include query iteration and black-box
barriers. Run locally with more repetitions and an idle machine before drawing
conclusions. Payload-byte output excludes vector headers and allocation overhead.
