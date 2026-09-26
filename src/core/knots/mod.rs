pub fn build_linear_knots(start: f64, end: f64, n_knots: usize, multiplicity: usize) -> Vec<f64> {
    let n_internal = n_knots - 2 * (multiplicity - 1);
    let step = (end - start) / ((n_internal - 1) as f64);

    std::iter::repeat_n(start, multiplicity - 1)
        .chain((1..=n_internal).map(|i| start + step * (i - 1) as f64))
        .chain(std::iter::repeat_n(end, multiplicity - 1))
        .collect()
}

pub fn snap(knots: &[f64], r0: f64) -> f64 {
    knots
        .iter()
        .copied()
        .filter(|z| !z.is_nan())
        .min_by(|a, b| {
            let da = (a - r0).abs();
            let db = (b - r0).abs();
            da.partial_cmp(&db).unwrap()
        })
        .unwrap()
}

#[cfg(test)]
mod tests;
