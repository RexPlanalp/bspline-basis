// Reserved for the integration API currently under development.
#[allow(dead_code)]
enum Quadrature {
    Fixed { order: usize },
    Adaptive { atol: f64, rtol: f64 },
}
