use num_complex::{Complex64, ComplexFloat};
use std::{hint::black_box, time::Instant};

const MAX_DEGREE: usize = 12;

// An empty imaginary array represents entirely real knots. Otherwise,
// real[j] and imaginary[j] are the components of the same knot.
struct KnotVector {
    real: Vec<f64>,
    imaginary: Vec<f64>,
    real_support: Vec<bool>,
    degree: usize,
}

impl KnotVector {
    fn new(values: &[Complex64], degree: usize) -> Self {
        assert!(values.len() >= degree + 2);
        Self {
            degree,
            real_support: values
                .windows(degree + 2)
                .map(|support| support.iter().all(|z| z.im == 0.0))
                .collect(),
            real: values.iter().map(|z| z.re).collect(),
            imaginary: if values.iter().all(|z| z.im == 0.0) {
                Vec::new()
            } else {
                values.iter().map(|z| z.im).collect()
            },
        }
    }
}

// Static dispatch lets all layouts use exactly the same recurrence.
trait Knots {
    type Scalar: ComplexFloat<Real = f64> + From<f64>;
    fn at(&self, index: usize) -> Self::Scalar;
    #[inline]
    fn evaluate(&self, i: usize, x: Self::Scalar, degree: usize) -> Self::Scalar {
        evaluate_iterative(self, i, x, degree)
    }
}

impl Knots for KnotVector {
    type Scalar = Complex64;
    #[inline]
    fn evaluate(&self, i: usize, x: Complex64, degree: usize) -> Complex64 {
        assert_eq!(degree, self.degree);
        if self.real_support[i] && x.im == 0.0 {
            Complex64::from(evaluate_iterative(self.real.as_slice(), i, x.re, degree))
        } else {
            evaluate_iterative(self, i, x, degree)
        }
    }
    #[inline]
    fn at(&self, index: usize) -> Complex64 {
        Complex64::new(
            self.real[index],
            if self.imaginary.is_empty() {
                0.0
            } else {
                self.imaginary[index]
            },
        )
    }
}

impl<S: ComplexFloat<Real = f64> + From<f64>> Knots for [S] {
    type Scalar = S;
    #[inline]
    fn at(&self, index: usize) -> S {
        self[index]
    }
}

// Evaluate one basis function. Like the legacy implementation, support is
// half-open and ordered by real part (suitable for the ECS contours here).
#[inline]
fn evaluate<K: Knots + ?Sized>(knots: &K, i: usize, x: K::Scalar, degree: usize) -> K::Scalar {
    knots.evaluate(i, x, degree)
}

// Bottom-up, in-place Cox-de Boor: no recursive calls in any path.
#[inline]
fn evaluate_iterative<K: Knots + ?Sized>(
    knots: &K,
    i: usize,
    x: K::Scalar,
    degree: usize,
) -> K::Scalar {
    assert!(degree <= MAX_DEGREE);
    let zero = K::Scalar::from(0.0);
    let one = K::Scalar::from(1.0);
    if x.re() < knots.at(i).re() || x.re() >= knots.at(i + degree + 1).re() {
        return zero;
    }
    let mut values = [zero; MAX_DEGREE + 1];
    for (j, value) in values.iter_mut().enumerate().take(degree + 1) {
        if knots.at(i + j).re() <= x.re() && x.re() < knots.at(i + j + 1).re() {
            *value = one;
        }
    }
    for d in 1..=degree {
        for j in 0..=degree - d {
            let left = knots.at(i + j);
            let right = knots.at(i + j + 1);
            let left_end = knots.at(i + j + d);
            let right_end = knots.at(i + j + d + 1);
            let a = left_end - left;
            let b = right_end - right;
            let first = if a == zero {
                zero
            } else {
                (x - left) / a * values[j]
            };
            let second = if b == zero {
                zero
            } else {
                (right_end - x) / b * values[j + 1]
            };
            values[j] = first + second;
        }
    }
    values[0]
}

fn map(x: f64, ecs: f64) -> Complex64 {
    if x > ecs {
        Complex64::new(ecs, 0.0) + (x - ecs) * Complex64::from_polar(1.0, 0.4)
    } else {
        Complex64::from(x)
    }
}

fn fixture(degree: usize, ecs: f64) -> (Vec<Complex64>, Vec<(usize, Complex64)>) {
    const SPANS: usize = 128;
    let mut knots = vec![map(0.0, ecs); degree];
    knots.extend((0..=SPANS).map(|j| map(j as f64 / SPANS as f64, ecs)));
    knots.extend(std::iter::repeat_n(map(1.0, ecs), degree));
    let mut queries = Vec::new();
    for span in 0..SPANS {
        for offset in [0.2, 0.5, 0.8] {
            let x = map((span as f64 + offset) / SPANS as f64, ecs);
            // Evaluate only the degree+1 active functions, avoiding an
            // artificially cheap benchmark dominated by support rejection.
            for i in span..=span + degree {
                queries.push((i, x));
            }
        }
    }
    (knots, queries)
}

fn bench<K: Knots + ?Sized>(
    label: &str,
    knots: &K,
    queries: &[(usize, K::Scalar)],
    degree: usize,
    rounds: usize,
) {
    // Warm up before taking seven samples; report median and range.
    for &(i, x) in queries {
        black_box(evaluate(
            black_box(knots),
            black_box(i),
            black_box(x),
            black_box(degree),
        ));
    }
    let mut samples = Vec::new();
    for _ in 0..7 {
        let start = Instant::now();
        for _ in 0..rounds {
            for &(i, x) in black_box(queries) {
                black_box(evaluate(
                    black_box(knots),
                    black_box(i),
                    black_box(x),
                    black_box(degree),
                ));
            }
        }
        samples.push(start.elapsed().as_secs_f64() * 1e9 / (queries.len() * rounds) as f64);
    }
    samples.sort_by(f64::total_cmp);
    println!(
        "{label:28} {:9.2} ns/eval  [{:.2}, {:.2}]",
        samples[3], samples[0], samples[6]
    );
}

fn main() {
    let rounds: usize = std::env::args()
        .nth(1)
        .map_or(100, |s| s.parse().expect("rounds must be an integer"));
    assert!(rounds > 0);
    for degree in [1, 3, 5, 8] {
        for ecs in [1.0, 0.5, 0.9, 0.95] {
            let (knots, queries) = fixture(degree, ecs);
            let split = KnotVector::new(&knots, degree);
            println!(
                "\ndegree={degree}, ECS start={ecs}, {} knots, {} queries/sample x {rounds} rounds",
                knots.len(),
                queries.len()
            );
            println!(
                "payload bytes: split={}, complex={}",
                8 * (split.real.len() + split.imaginary.len()),
                16 * knots.len()
            );
            let real_queries = queries
                .iter()
                .filter(|&&(i, x)| split.real_support[i] && x.im == 0.0)
                .count();
            println!(
                "split arithmetic: {real_queries} real, {} complex queries; {} bytes support flags",
                queries.len() - real_queries,
                split.real_support.len()
            );
            bench(
                "split / adaptive arithmetic",
                &split,
                &queries,
                degree,
                rounds,
            );
            bench("Vec<Complex64>", knots.as_slice(), &queries, degree, rounds);
            if ecs == 1.0 {
                let real_queries: Vec<_> = queries.iter().map(|&(i, x)| (i, x.re)).collect();
                bench(
                    "Vec<f64>",
                    split.real.as_slice(),
                    &real_queries,
                    degree,
                    rounds,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layouts_agree_and_partition_unity() {
        for degree in [0, 1, 3, 5, 8, 12] {
            for ecs in [1.0, 0.5, 0.9, 0.95] {
                let (knots, queries) = fixture(degree, ecs);
                let split = KnotVector::new(&knots, degree);
                assert_eq!(split.imaginary.is_empty(), ecs == 1.0);
                for active in queries.chunks_exact(degree + 1) {
                    let mut sum = Complex64::from(0.0);
                    for &(i, x) in active {
                        let actual = evaluate(&split, i, x, degree);
                        assert!((actual - evaluate(knots.as_slice(), i, x, degree)).norm() < 1e-12);
                        if ecs == 1.0 {
                            assert!(
                                (actual - evaluate(split.real.as_slice(), i, x.re, degree)).norm()
                                    < 1e-12
                            );
                        }
                        sum += actual;
                    }
                    assert!((sum - Complex64::from(1.0)).norm() < 1e-12);
                }
                assert_eq!(
                    evaluate(&split, 0, map(-1.0, ecs), degree),
                    Complex64::from(0.0)
                );
                assert_eq!(
                    evaluate(&split, 0, map(1.0, ecs), degree),
                    Complex64::from(0.0)
                );
            }
        }
    }

    #[test]
    fn dispatch_checks_full_support_and_evaluation_point() {
        let knots = [
            Complex64::from(0.0),
            Complex64::from(1.0),
            Complex64::from(2.0),
            Complex64::new(3.0, 0.5),
            Complex64::from(4.0),
            Complex64::from(5.0),
        ];
        let split = KnotVector::new(&knots, 1);
        assert!(split.real_support[0]);
        assert!(!split.real_support[1]);
        assert!(!split.real_support[2]);
        for (i, x) in [
            (0, Complex64::new(0.5, 0.1)),
            (1, Complex64::from(1.5)),
            (2, Complex64::new(3.2, 0.3)),
        ] {
            assert!(
                (evaluate(&split, i, x, 1) - evaluate(knots.as_slice(), i, x, 1)).norm() < 1e-12
            );
        }
        // Fully complex storage, with no real prefix, must also work.
        let shifted: Vec<_> = knots.iter().map(|z| z + Complex64::new(0.0, 1.0)).collect();
        let split = KnotVector::new(&shifted, 1);
        assert!(split.real_support.iter().all(|&real| !real));
        let x = Complex64::new(0.5, 1.0);
        assert!((evaluate(&split, 0, x, 1) - evaluate(shifted.as_slice(), 0, x, 1)).norm() < 1e-12);
    }

    #[test]
    fn known_cubic_value() {
        let knots = [0.0, 1.0, 2.0, 3.0, 4.0];
        assert!((evaluate(knots.as_slice(), 0, 2.0, 3) - 2.0 / 3.0).abs() < 1e-14);
    }
}
