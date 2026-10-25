enum Quadrature {
    Fixed {order: usize},
    Adaptive {atol: f64, rtol: f64}
}