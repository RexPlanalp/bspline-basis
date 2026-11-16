use super::BSplineScalar;
use num_complex::{Complex64, ComplexFloat};

fn test_real_conversion<T: BSplineScalar>() {
    let x = <T as From<f64>>::from(3.5);

    assert_eq!(x.re(), 3.5);
    assert_eq!(x.im(), 0.0);
}

fn test_usize_conversion<T: BSplineScalar>() {
    let x = <T as From<f64>>::from(4_usize as f64);

    assert_eq!(x.re(), 4.0);
    assert_eq!(x.im(), 0.0);
}

fn test_real_and_imag<T: BSplineScalar>() {
    let x = <T as From<f64>>::from(3.5);

    assert_eq!(x.re(), 3.5);
    assert_eq!(x.im(), 0.0);
}

fn test_conjugate<T: BSplineScalar>() {
    let x = <T as From<f64>>::from(3.5);
    let y = x.conj();

    assert_eq!(y.re(), x.re());
    assert_eq!(y.im(), -x.im());
}

fn test_magnitude<T: BSplineScalar>() {
    let x = <T as From<f64>>::from(-3.5);

    assert_eq!(x.abs(), 3.5);
}

// -----------------------------------------------------------------------------
// f64
// -----------------------------------------------------------------------------

#[test]
fn f64_real_conversion() {
    test_real_conversion::<f64>();
}

#[test]
fn f64_usize_conversion() {
    test_usize_conversion::<f64>();
}

#[test]
fn f64_real_and_im() {
    test_real_and_imag::<f64>();
}

#[test]
fn f64_conjugate() {
    test_conjugate::<f64>();
}

#[test]
fn f64_magnitude() {
    test_magnitude::<f64>();
}

// -----------------------------------------------------------------------------
// Complex64
// -----------------------------------------------------------------------------

#[test]
fn complex64_real_conversion() {
    test_real_conversion::<Complex64>();
}

#[test]
fn complex64_usize_conversion() {
    test_usize_conversion::<Complex64>();
}

#[test]
fn complex64_real_and_im() {
    let x = Complex64::new(3.0, 4.0);

    assert_eq!(x.re(), 3.0);
    assert_eq!(x.im(), 4.0);
}

#[test]
fn complex64_conjugate() {
    let x = Complex64::new(3.0, 4.0);

    let y = x.conj();

    assert_eq!(y.re(), 3.0);
    assert_eq!(y.im(), -4.0);
}

#[test]
fn complex64_magnitude() {
    let x = Complex64::new(3.0, 4.0);

    assert_eq!(x.abs(), 5.0);
}
