use super::GL_QUADRATURE;

#[test]
fn gauss_legendre_rules_integrate_monomials_through_their_exactness_degree() {
    for (index, &(roots, weights)) in GL_QUADRATURE.iter().enumerate() {
        let points = index + 1;
        assert_eq!(roots.len(), points);
        assert_eq!(weights.len(), points);
        for power in 0..(2 * points) {
            let actual: f64 = roots
                .iter()
                .zip(weights)
                .map(|(&x, &w)| w * x.powi(power as i32))
                .sum();
            let expected = if power % 2 == 0 {
                2.0 / (power + 1) as f64
            } else {
                0.0
            };
            assert!(
                (actual - expected).abs() < 1e-13,
                "{points} points, power {power}: {actual} != {expected}"
            );
        }
    }
}
