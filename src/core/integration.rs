use std::cmp::{max, min};

use crate::BSplineScalar;

pub(crate) fn integrate<S, F>(
    i: usize,
    j: usize,
    knots: &[S],
    degree: usize,
    roots: &[f64],
    weights: &[f64],
    integrand: F,
) -> S
where
    S: BSplineScalar,
    F: Fn(usize, usize, S, &[S], usize) -> S,
{
    let mut result = S::zero();

    let half = <S as From<f64>>::from(0.5);

    let (lower, upper) = (max(i, j), min(i, j) + degree);

    for k in lower..=upper {
        let (a, b) = (knots[k], knots[k + 1]);

        if a == b {
            continue;
        }

        let half_b_minus_a = half * (b - a);
        let half_b_plus_a = half * (b + a);

        for (r, w) in roots.iter().zip(weights.iter()) {
            let r = <S as From<f64>>::from(*r);
            let w = <S as From<f64>>::from(*w) * half_b_minus_a;

            let x = half_b_minus_a * r + half_b_plus_a;

            result = result + w * integrand(i, j, x, knots, degree);
        }
    }

    result
}

pub(crate) const GL_QUADRATURE: &[(&[f64], &[f64])] = &[
    (&[0.0], &[2.0]),
    (
        &[-0.577_350_269_189_625_7, 0.577_350_269_189_625_7],
        &[1.0, 1.0],
    ),
    (
        &[-0.774_596_669_241_483_4, 0.0, 0.774_596_669_241_483_4],
        &[
            0.555_555_555_555_555_6,
            0.888_888_888_888_888_8,
            0.555_555_555_555_555_6,
        ],
    ),
    (
        &[
            -0.861_136_311_594_052_6,
            -0.33998104358485626,
            0.33998104358485626,
            0.861_136_311_594_052_6,
        ],
        &[
            0.34785484513745386,
            0.652_145_154_862_546_1,
            0.652_145_154_862_546_1,
            0.34785484513745386,
        ],
    ),
    (
        &[
            -0.906_179_845_938_664,
            -0.538_469_310_105_683_1,
            0.0,
            0.538_469_310_105_683_1,
            0.906_179_845_938_664,
        ],
        &[
            0.23692688505618909,
            0.47862867049936647,
            0.568_888_888_888_888_9,
            0.47862867049936647,
            0.23692688505618909,
        ],
    ),
    (
        &[
            -0.932_469_514_203_152,
            -0.661_209_386_466_264_5,
            -0.238_619_186_083_196_9,
            0.238_619_186_083_196_9,
            0.661_209_386_466_264_5,
            0.932_469_514_203_152,
        ],
        &[
            0.17132449237917035,
            0.360_761_573_048_138_6,
            0.46791393457269105,
            0.46791393457269105,
            0.360_761_573_048_138_6,
            0.17132449237917035,
        ],
    ),
    (
        &[
            -0.949_107_912_342_758_5,
            -0.741_531_185_599_394_5,
            -0.405_845_151_377_397_2,
            0.0,
            0.405_845_151_377_397_2,
            0.741_531_185_599_394_5,
            0.949_107_912_342_758_5,
        ],
        &[
            0.129_484_966_168_869_7,
            0.27970539148927667,
            0.381_830_050_505_118_9,
            0.417_959_183_673_469_4,
            0.381_830_050_505_118_9,
            0.27970539148927667,
            0.129_484_966_168_869_7,
        ],
    ),
    (
        &[
            -0.960_289_856_497_536_2,
            -0.796_666_477_413_626_7,
            -0.525_532_409_916_329,
            -0.183_434_642_495_649_8,
            0.183_434_642_495_649_8,
            0.525_532_409_916_329,
            0.796_666_477_413_626_7,
            0.960_289_856_497_536_2,
        ],
        &[
            0.10122853629037626,
            0.22238103445337447,
            0.31370664587788729,
            0.362_683_783_378_362,
            0.362_683_783_378_362,
            0.31370664587788729,
            0.22238103445337447,
            0.10122853629037626,
        ],
    ),
    (
        &[
            -0.968_160_239_507_626_1,
            -0.836_031_107_326_635_8,
            -0.613_371_432_700_590_4,
            -0.324_253_423_403_808_9,
            0.0,
            0.324_253_423_403_808_9,
            0.613_371_432_700_590_4,
            0.836_031_107_326_635_8,
            0.968_160_239_507_626_1,
        ],
        &[
            0.08127438836157441,
            0.180_648_160_694_857_4,
            0.26061069640293546,
            0.31234707704000284,
            0.330_239_355_001_259_8,
            0.31234707704000284,
            0.26061069640293546,
            0.180_648_160_694_857_4,
            0.08127438836157441,
        ],
    ),
    (
        &[
            -0.973_906_528_517_171_7,
            -0.865_063_366_688_984_5,
            -0.679_409_568_299_024_4,
            -0.433_395_394_129_247_2,
            -0.14887433898163121,
            0.14887433898163121,
            0.433_395_394_129_247_2,
            0.679_409_568_299_024_4,
            0.865_063_366_688_984_5,
            0.973_906_528_517_171_7,
        ],
        &[
            0.06667134430868814,
            0.149_451_349_150_580_6,
            0.21908636251598204,
            0.26926671930999636,
            0.29552422471475287,
            0.29552422471475287,
            0.26926671930999636,
            0.21908636251598204,
            0.149_451_349_150_580_6,
            0.06667134430868814,
        ],
    ),
    (
        &[
            -0.978_228_658_146_057,
            -0.887_062_599_768_095_3,
            -0.730_152_005_574_049_4,
            -0.519_096_129_206_811_8,
            -0.26954315595234497,
            0.0,
            0.26954315595234497,
            0.519_096_129_206_811_8,
            0.730_152_005_574_049_4,
            0.887_062_599_768_095_3,
            0.978_228_658_146_057,
        ],
        &[
            0.05566856711617367,
            0.125_580_369_464_904_6,
            0.18629021092773425,
            0.23319376459199048,
            0.26280454451024666,
            0.272_925_086_777_900_6,
            0.26280454451024666,
            0.23319376459199048,
            0.18629021092773425,
            0.125_580_369_464_904_6,
            0.05566856711617367,
        ],
    ),
    (
        &[
            -0.981_560_634_246_719_2,
            -0.904_117_256_370_474_9,
            -0.769_902_674_194_304_7,
            -0.587_317_954_286_617_5,
            -0.367_831_498_998_180_2,
            -0.125_233_408_511_468_9,
            0.125_233_408_511_468_9,
            0.367_831_498_998_180_2,
            0.587_317_954_286_617_5,
            0.769_902_674_194_304_7,
            0.904_117_256_370_474_9,
            0.981_560_634_246_719_2,
        ],
        &[
            0.04717533638651183,
            0.10693932599531843,
            0.16007832854334623,
            0.20316742672306592,
            0.233_492_536_538_354_8,
            0.249_147_045_813_402_8,
            0.249_147_045_813_402_8,
            0.233_492_536_538_354_8,
            0.20316742672306592,
            0.16007832854334623,
            0.10693932599531843,
            0.04717533638651183,
        ],
    ),
    (
        &[
            -0.984_183_054_718_588_1,
            -0.917_598_399_222_977_9,
            -0.801_578_090_733_309_9,
            -0.642_349_339_440_340_2,
            -0.448_492_751_036_446_8,
            -0.230_458_315_955_134_8,
            0.0,
            0.230_458_315_955_134_8,
            0.448_492_751_036_446_8,
            0.642_349_339_440_340_2,
            0.801_578_090_733_309_9,
            0.917_598_399_222_977_9,
            0.984_183_054_718_588_1,
        ],
        &[
            0.040_484_004_765_315_88,
            0.092_121_499_837_728_45,
            0.138_873_510_219_787_25,
            0.178_145_980_761_945_74,
            0.207_816_047_536_888_5,
            0.226_283_180_262_897_23,
            0.232_551_553_230_873_9,
            0.226_283_180_262_897_23,
            0.207_816_047_536_888_5,
            0.178_145_980_761_945_74,
            0.138_873_510_219_787_25,
            0.092_121_499_837_728_45,
            0.040_484_004_765_315_88,
        ],
    ),
];
#[cfg(test)]
mod tests {
    use super::{GL_QUADRATURE, integrate};
    use crate::core::evaluation::{b, db};
    use approx::assert_abs_diff_eq;
    use num_complex::Complex64;

    const EPSILON: f64 = 1e-12;

    #[test]
    fn every_quadrature_rule_integrates_polynomials_through_its_exact_degree() {
        let knots = [-1.0, 1.0];
        for (index, &(roots, weights)) in GL_QUADRATURE.iter().enumerate() {
            let n = index + 1;
            assert_eq!(roots.len(), n);
            assert_eq!(weights.len(), n);
            assert!(roots.iter().all(|r| r.abs() < 1.0));
            assert!(weights.iter().all(|&w| w > 0.0));
            for power in 0..2 * n {
                let actual = integrate(0, 0, &knots, 0, roots, weights, |_, _, x, _, _| {
                    x.powi(power as i32)
                });
                let expected = if power % 2 == 0 {
                    2.0 / (power + 1) as f64
                } else {
                    0.0
                };
                assert_abs_diff_eq!(actual, expected, epsilon = EPSILON);
            }
        }
    }

    #[test]
    fn maps_quadrature_to_nonuniform_spans_and_forwards_arguments() {
        let knots = [-2.0, -1.5, 0.25, 2.0, 4.0, 7.0];
        let (roots, weights) = GL_QUADRATURE[1];
        // Supports of indices 1 and 2 at degree 2 overlap on [0.25, 4].
        for (i, j) in [(1, 2), (2, 1)] {
            let actual = integrate(
                i,
                j,
                &knots,
                2,
                roots,
                weights,
                |a, b, x, passed_knots, degree| {
                    assert_eq!((a, b, degree), (i, j, 2));
                    assert!(std::ptr::eq(passed_knots, knots.as_slice()));
                    assert!(x > 0.25 && x < 4.0);
                    x * x
                },
            );
            assert_abs_diff_eq!(
                actual,
                (4.0_f64.powi(3) - 0.25_f64.powi(3)) / 3.0,
                epsilon = EPSILON
            );
        }
    }

    #[test]
    fn disjoint_support_does_not_evaluate_integrand() {
        let knots = [0.0, 1.0, 2.0, 3.0, 4.0];
        let (roots, weights) = GL_QUADRATURE[0];
        for (i, j) in [(0, 2), (2, 0)] {
            let actual = integrate(i, j, &knots, 1, roots, weights, |_, _, _, _, _| {
                panic!("disjoint supports must not evaluate the integrand")
            });
            assert_abs_diff_eq!(actual, 0.0, epsilon = EPSILON);
        }
    }

    #[test]
    fn skips_repeated_knots_including_zero_width_overlap() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let (roots, weights) = GL_QUADRATURE[0];
        let actual = integrate(0, 0, &knots, 2, roots, weights, |_, _, x, _, _| {
            assert!(x > 0.0 && x < 1.0);
            1.0
        });
        assert_abs_diff_eq!(actual, 1.0, epsilon = EPSILON);

        let collapsed = [0.5; 6];
        let actual = integrate(0, 1, &collapsed, 2, roots, weights, |_, _, _, _, _| {
            panic!("zero-width spans must be skipped")
        });
        assert_abs_diff_eq!(actual, 0.0, epsilon = EPSILON);
    }

    #[test]
    fn linear_basis_mass_and_stiffness_match_analytic_matrices() {
        let knots = [0.0, 0.0, 2.0, 2.0];
        let (roots, weights) = GL_QUADRATURE[1];
        let mass = [[2.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0]];
        let stiffness = [[0.5, -0.5], [-0.5, 0.5]];
        for i in 0..2 {
            for j in 0..2 {
                let m = integrate(i, j, &knots, 1, roots, weights, |i, j, x, knots, degree| {
                    b(i, x, knots, degree) * b(j, x, knots, degree)
                });
                let k = integrate(i, j, &knots, 1, roots, weights, |i, j, x, knots, degree| {
                    db(i, x, knots, degree) * db(j, x, knots, degree)
                });
                assert_abs_diff_eq!(m, mass[i][j], epsilon = EPSILON);
                assert_abs_diff_eq!(k, stiffness[i][j], epsilon = EPSILON);
            }
        }
    }

    #[test]
    fn complex_contour_integrals_include_complex_measure() {
        // A piecewise contour with a bend, not a single global affine mapping.
        let knots = [
            Complex64::new(0.0, 0.0),
            Complex64::new(1.0, 0.0),
            Complex64::new(2.0, 1.0),
            Complex64::new(3.0, 2.0),
        ];
        let (roots, weights) = GL_QUADRATURE[1];
        let constant = integrate(0, 0, &knots, 2, roots, weights, |_, _, _, _, _| {
            Complex64::new(1.0, 0.0)
        });
        assert!((constant - (knots[3] - knots[0])).norm() < EPSILON);
        let quadratic = integrate(0, 0, &knots, 2, roots, weights, |_, _, z, _, _| z * z);
        let expected = (knots[3].powu(3) - knots[0].powu(3)) / 3.0;
        assert!((quadratic - expected).norm() < EPSILON);
    }

    #[test]
    fn complex_linear_mass_uses_bilinear_product() {
        let start = Complex64::new(0.5, -0.25);
        let length = Complex64::new(2.0, 1.0);
        let knots = [start, start, start + length, start + length];
        let (roots, weights) = GL_QUADRATURE[1];
        for i in 0..2 {
            for j in 0..2 {
                let actual =
                    integrate(i, j, &knots, 1, roots, weights, |i, j, z, knots, degree| {
                        b(i, z, knots, degree) * b(j, z, knots, degree)
                    });
                let expected = length / if i == j { 3.0 } else { 6.0 };
                assert!((actual - expected).norm() < EPSILON);
            }
        }
    }
}
