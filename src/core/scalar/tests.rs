use super::BSplineScalar;
use num_complex::Complex64;

fn test_real_conversion<T: BSplineScalar>() {
    let x = T::from_f64(3.5);

    assert_eq!(x.real(), 3.5);
    assert_eq!(x.imag(), 0.0);
}

fn test_usize_conversion<T: BSplineScalar>() {
    let x = T::from_usize(4);

    assert_eq!(x.real(), 4.0);
    assert_eq!(x.imag(), 0.0);
}

fn test_real_and_imag<T: BSplineScalar>() {
    let x = T::from_f64(3.5);

    assert_eq!(x.real(), 3.5);
    assert_eq!(x.imag(), 0.0);
}

fn test_conjugate<T: BSplineScalar>() {
    let x = T::from_f64(3.5);
    let y = x.conj();

    assert_eq!(y.real(), x.real());
    assert_eq!(y.imag(), -x.imag());
}

fn test_magnitude<T: BSplineScalar>() {
    let x = T::from_f64(-3.5);

    assert_eq!(x.mag(), 3.5);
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
fn f64_real_and_imag() {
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
fn complex64_real_and_imag() {
    let x = Complex64::new(3.0, 4.0);

    assert_eq!(BSplineScalar::real(x), 3.0);
    assert_eq!(BSplineScalar::imag(x), 4.0);
}

#[test]
fn complex64_conjugate() {
    let x = Complex64::new(3.0, 4.0);

    let y = BSplineScalar::conj(x);

    assert_eq!(BSplineScalar::real(y), 3.0);
    assert_eq!(BSplineScalar::imag(y), -4.0);
}

#[test]
fn complex64_magnitude() {
    let x = Complex64::new(3.0, 4.0);

    assert_eq!(BSplineScalar::mag(x), 5.0);
}