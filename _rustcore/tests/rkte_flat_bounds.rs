use bianchi_rustcore::kinetic::flat_streaming::{flat_single_rank_bounds, FlatBoundEvaluation};

#[test]
fn flat_bound_zero_phase_and_input_contract() {
    let zero = flat_single_rank_bounds(2, -2, 2, 2, 0.).unwrap();
    assert_eq!(zero.angular_tail, 0.);
    assert_eq!(zero.projected_state, 0.);
    assert_eq!(zero.whole_state, 0.);
    assert_eq!(zero.evaluation, FlatBoundEvaluation::ExactZero);
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(flat_single_rank_bounds(2, 2, 2, 6, x).is_err());
    }
    assert!(flat_single_rank_bounds(2, 2, 2, 1, 1.).is_err());
    assert!(flat_single_rank_bounds(2, 0, 1, 6, 1.).is_err());
    assert!(flat_single_rank_bounds(0, 3, 2, 6, 1.).is_err());
    assert!(flat_single_rank_bounds(i64::MIN, 0, 2, 6, 1.).is_err());
}

#[test]
fn positive_series_matches_independent_high_precision_values() {
    // Independent 80-digit mpmath evaluation of the positive defining series,
    // 500 terms after n = L-l0+1; its geometric residual is below 1e-100.
    // These compare numerical evaluation, not an interval rounding certificate.
    for (l0, l, x, reference) in [
        (2, 14, 6., 0.003_890_079_002_697_666_6),
        (2, 28, 10., 1.845_540_921_695_298_4e-8),
        (0, 6, 0.1, 7.451_822_360_176_128e-13),
        (0, 0, 0.1, 0.103_503_432_363_931_36),
    ] {
        let b = flat_single_rank_bounds(0, 0, l0, l, x).unwrap();
        assert_eq!(b.evaluation, FlatBoundEvaluation::SeriesEstimate);
        let series = b.series_upper_estimate.unwrap();
        assert!(
            (series / reference - 1.).abs() < 3e-13,
            "{l0} {l} {x}: {series}"
        );
        assert!(b.omitted_series_upper_estimate.unwrap() > 0.);
        assert!(b.summed_terms > 0);
        assert!((b.projected_state - x * series).abs() < 1e-14 * reference);
        let negative = flat_single_rank_bounds(0, 0, l0, l, -x).unwrap();
        assert_eq!(b, negative);
    }
}

#[test]
fn large_phase_uses_unitary_bounds_and_underflow_is_visible() {
    let large = flat_single_rank_bounds(2, 2, 2, 6, 1e200).unwrap();
    assert_eq!(large.evaluation, FlatBoundEvaluation::UnitaryFallback);
    assert_eq!(
        (large.angular_tail, large.projected_state, large.whole_state),
        (1., 2., 2.)
    );
    assert!(large.series_upper_estimate.is_none());
    let tiny = flat_single_rank_bounds(0, 0, 0, 6, 1e-300).unwrap();
    assert!(tiny.positive_underflow_guard);
    assert!(tiny.angular_tail > 0. && tiny.angular_tail < 1e-200);
    assert!(tiny.projected_state > 0. && tiny.projected_state < 1e-200);
    assert!(tiny.whole_state.is_finite());
}

#[test]
fn angular_rank_has_no_fixed_ceiling_and_large_work_uses_a_valid_fallback() {
    let beyond_existing_transform_limit = flat_single_rank_bounds(0, 0, 0, 4096, 1.).unwrap();
    assert_eq!(
        beyond_existing_transform_limit.evaluation,
        FlatBoundEvaluation::SeriesEstimate
    );
    let large_work = flat_single_rank_bounds(0, 0, 0, 1_000_000, 1.).unwrap();
    assert_eq!(large_work.evaluation, FlatBoundEvaluation::UnitaryFallback);
    assert_eq!(
        (
            large_work.angular_tail,
            large_work.projected_state,
            large_work.whole_state
        ),
        (1., 2., 2.)
    );
    assert_eq!(
        flat_single_rank_bounds(0, 0, 0, usize::MAX, 1.)
            .unwrap()
            .evaluation,
        FlatBoundEvaluation::UnitaryFallback
    );
}
