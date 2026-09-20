use super::builders::build_linear_knots;
#[test]
fn builds_linear_knots_with_multiplicity_one() {
    let knots = build_linear_knots(0.0, 1.0, 5, 1);

    assert_eq!(knots, vec![0.0, 0.25, 0.5, 0.75, 1.0]);
}

#[test]
fn builds_linear_knots_with_multiplicity_two() {
    let knots = build_linear_knots(0.0, 1.0, 6, 2);

    assert_eq!(knots, vec![0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0,]);
}

#[test]
fn builds_linear_knots_with_multiplicity_three() {
    let knots = build_linear_knots(0.0, 1.0, 8, 3);

    assert_eq!(
        knots,
        vec![0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0,]
    );
}

#[test]
fn produces_requested_number_of_knots() {
    let n_knots = 10;

    let knots = build_linear_knots(-2.0, 3.0, n_knots, 3);

    assert_eq!(knots.len(), n_knots);
}

#[test]
fn starts_and_ends_at_requested_values() {
    let knots = build_linear_knots(-5.0, 10.0, 9, 2);

    assert_eq!(knots.first().copied(), Some(-5.0));
    assert_eq!(knots.last().copied(), Some(10.0));
}

#[test]
fn repeats_endpoints_according_to_multiplicity() {
    let multiplicity = 3;
    let knots = build_linear_knots(0.0, 4.0, 9, multiplicity);

    let start_count = knots.iter().filter(|&&x| x == 0.0).count();
    let end_count = knots.iter().filter(|&&x| x == 4.0).count();

    assert_eq!(start_count, multiplicity);
    assert_eq!(end_count, multiplicity);
}

#[test]
fn internal_knots_are_evenly_spaced() {
    let knots = build_linear_knots(0.0, 4.0, 7, 2);

    assert_eq!(knots, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]);
}

#[test]
fn supports_negative_ranges() {
    let knots = build_linear_knots(-2.0, 2.0, 5, 1);

    assert_eq!(knots, vec![-2.0, -1.0, 0.0, 1.0, 2.0]);
}

#[test]
fn supports_nonzero_start() {
    let knots = build_linear_knots(10.0, 14.0, 5, 1);

    assert_eq!(knots, vec![10.0, 11.0, 12.0, 13.0, 14.0]);
}
