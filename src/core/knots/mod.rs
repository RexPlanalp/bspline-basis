#[allow(dead_code)]
pub fn build_linear_knots(start: f64, end: f64, n_knots: usize, multiplicity: usize) -> Vec<f64> {
    let n_internal = n_knots - 2 * (multiplicity - 1);
    let step = (end - start) / ((n_internal - 1) as f64);

    std::iter::repeat_n(start, multiplicity - 1)
        .chain((1..=n_internal).map(|i| start + step * (i - 1) as f64))
        .chain(std::iter::repeat_n(end, multiplicity - 1))
        .collect()
}

#[cfg(test)]
mod tests;
