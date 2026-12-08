use clothoid::{CurveSample, Error, G2Curve, Pose, fit_g2};
use std::f64::consts::{FRAC_PI_2, TAU};

fn state(x: f64, y: f64, heading: f64, curvature: f64) -> CurveSample {
    CurveSample {
        pose: Pose::new(x, y, heading),
        curvature,
    }
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}

fn validate(start: CurveSample, end: CurveSample) -> G2Curve {
    let curve = fit_g2(start, end).unwrap();
    assert_eq!(curve.start(), start);
    let actual = curve.end().unwrap();
    let chord = (end.pose.position.x - start.pose.position.x)
        .hypot(end.pose.position.y - start.pose.position.y);
    close(actual.pose.position.x, end.pose.position.x, 1e-10 * chord);
    close(actual.pose.position.y, end.pose.position.y, 1e-10 * chord);
    let (sin, cos) = (actual.pose.heading - end.pose.heading).sin_cos();
    assert!(sin.atan2(cos).abs() < 1e-10);
    close(actual.curvature, end.curvature, 1e-10 / chord);
    assert_eq!(curve.sample(0.0).unwrap(), start);
    assert_eq!(curve.sample(curve.length()).unwrap(), actual);
    for (i, pair) in curve.segments().windows(2).enumerate() {
        let join = pair[0].end().unwrap();
        assert_eq!(join.pose, pair[1].start());
        assert_eq!(join.curvature, pair[1].initial_curvature());
        assert_eq!(curve.sample(curve.segment_ends()[i]).unwrap(), join);
    }
    assert!(curve.segments().iter().all(|c| c.length() > 0.0));
    curve
}

#[test]
fn g2_line_and_circle() {
    let line = validate(state(0., 0., 0., 0.), state(4., 0., 0., 0.));
    close(line.length(), 4.0, 1e-12);
    for seg in line.segments() {
        close(seg.curvature_rate(), 0.0, 1e-12);
    }
    let arc = validate(state(0., 0., 0., 0.5), state(2., 2., FRAC_PI_2, 0.5));
    close(arc.length(), std::f64::consts::PI, 1e-12);
    for seg in arc.segments() {
        close(seg.initial_curvature(), 0.5, 1e-12);
        close(seg.curvature_rate(), 0.0, 1e-12);
    }
}

#[test]
fn g2_scaling_rotation_and_periodicity() {
    let start = state(0., 0., -0.4, 0.2);
    let end = state(1., 0., 0.6, -0.2);
    let curve = validate(start, end);

    for scale in [1e-6, 10.0, 1e6] {
        let angle = 0.75_f64;
        let transform = |s: CurveSample| {
            let p = s.pose.position;
            state(
                scale * (p.x * angle.cos() - p.y * angle.sin()),
                scale * (p.x * angle.sin() + p.y * angle.cos()),
                s.pose.heading + angle + TAU,
                s.curvature / scale,
            )
        };
        let transformed = validate(transform(start), transform(end));
        close(transformed.length() / scale, curve.length(), 1e-11);
        for (a, b) in curve.segments().iter().zip(transformed.segments()) {
            close(a.initial_curvature(), b.initial_curvature() * scale, 1e-10);
            close(a.curvature_rate(), b.curvature_rate() * scale * scale, 1e-9);
        }
    }
}

#[test]
fn g2_global_arc_length_sampling() {
    let path = validate(state(2., -1., -0.5, 0.3), state(5., 1., 0.7, -0.1));
    for i in 1..100 {
        let s = path.length() * i as f64 / 100.0;
        let h = path.length() * 1e-5;
        let plus = path.sample(s + h).unwrap().pose.position;
        let minus = path.sample(s - h).unwrap().pose.position;
        let tangent = path.sample(s).unwrap().tangent();
        close((plus.x - minus.x) / (2.0 * h), tangent.x, 2e-8);
        close((plus.y - minus.y) / (2.0 * h), tangent.y, 2e-8);
    }
    assert_eq!(path.sample(-1.), Err(Error::ParameterOutOfRange));
    assert_eq!(
        path.sample(path.length() + 1.),
        Err(Error::ParameterOutOfRange)
    );
    assert_eq!(path.sample(f64::NAN), Err(Error::NonFiniteInput));
}

#[test]
fn g2_rejects_invalid_inputs() {
    let start = state(0., 0., 0., 0.);
    assert_eq!(G2Curve::fit(start, start), Err(Error::CoincidentEndpoints));
    assert_eq!(
        G2Curve::fit(start, state(1., 0., 0., f64::NAN)),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        G2Curve::fit(start, state(f64::INFINITY, 0., 0., 0.)),
        Err(Error::NonFiniteInput)
    );
}

#[test]
fn g2_recovers_a_single_clothoid() {
    let original = clothoid::Clothoid::new(Pose::new(0., 0., 0.25), -0.2, 0.15, 3.0).unwrap();
    let reconstructed = validate(original.sample(0.).unwrap(), original.end().unwrap());
    close(reconstructed.length(), original.length(), 1e-10);
    for s in [0.5, 1.0, 1.5, 2.0, 2.5] {
        let a = original.sample(s).unwrap();
        let b = reconstructed.sample(s).unwrap();
        close(a.pose.position.x, b.pose.position.x, 1e-10);
        close(a.pose.position.y, b.pose.position.y, 1e-10);
        close(a.curvature, b.curvature, 1e-10);
    }
}

fn validate_alternative(
    path: &clothoid::CompositeCurve,
    start: CurveSample,
    end: CurveSample,
    count: usize,
) {
    assert_eq!(path.segments().len(), count);
    assert_eq!(path.continuity(), clothoid::Continuity::G2);
    assert_eq!(path.start(), start);
    let actual = path.end().unwrap();
    let chord = (end.pose.position.x - start.pose.position.x)
        .hypot(end.pose.position.y - start.pose.position.y);
    assert!(
        (actual.pose.position.x - end.pose.position.x)
            .hypot(actual.pose.position.y - end.pose.position.y)
            < 1e-10 * chord
    );
    let (s, c) = (actual.pose.heading - end.pose.heading).sin_cos();
    assert!(s.atan2(c).abs() < 1e-10);
    close(actual.curvature, end.curvature, 1e-10 / chord);
    for pair in path.segments().windows(2) {
        let join = pair[0].end().unwrap();
        assert_eq!(join.pose, pair[1].start());
        close(join.curvature, pair[1].initial_curvature(), 1e-10 / chord);
    }
    for arc in path.segments() {
        assert!(arc.length() > 0.);
    }
}

#[test]
fn two_arc_known_construction_and_degenerate_cases() {
    use clothoid::{Clothoid, fit_g2_two_arc};
    let first = Clothoid::new(Pose::new(1., -2., 0.3), 0.3, (-0.6 - 0.3) / 0.8, 0.8).unwrap();
    let join = first.end().unwrap();
    let second =
        Clothoid::new(join.pose, join.curvature, (0.5 - join.curvature) / 1.6, 1.6).unwrap();
    let start = first.sample(0.).unwrap();
    let end = second.end().unwrap();
    let path = fit_g2_two_arc(start, end).unwrap();
    validate_alternative(&path, start, end, 2);
    close(path.segments()[0].length(), 0.8, 1e-9);
    close(path.segments()[1].length(), 1.6, 1e-9);
    let angle = 0.6_f64;
    for scale in [1e-6, 1e6] {
        let transform = |s: CurveSample| {
            let p = s.pose.position;
            state(
                scale * (p.x * angle.cos() - p.y * angle.sin()),
                scale * (p.x * angle.sin() + p.y * angle.cos()),
                s.pose.heading + angle - TAU,
                s.curvature / scale,
            )
        };
        let a = transform(start);
        let b = transform(end);
        let transformed = fit_g2_two_arc(a, b).unwrap();
        validate_alternative(&transformed, a, b, 2);
        for (seg, original) in transformed.segments().iter().zip(path.segments()) {
            close(seg.length() / scale, original.length(), 1e-9);
        }
    }

    for c in [
        Clothoid::segment(Pose::new(0., 0., 0.), 4.).unwrap(),
        Clothoid::circle_arc(Pose::default(), 0.5, 3.).unwrap(),
        Clothoid::new(Pose::new(0., 0., 0.25), -0.2, 0.15, 3.).unwrap(),
    ] {
        let start = c.sample(0.).unwrap();
        let end = c.end().unwrap();
        let fitted = fit_g2_two_arc(start, end).unwrap();
        validate_alternative(&fitted, start, end, 2);
        close(fitted.length(), c.length(), 1e-9);
    }
}

#[test]
fn clc_known_construction_and_scaling() {
    use clothoid::{Clothoid, fit_g2_clc};
    let first = Clothoid::new(Pose::new(-1., 2., -0.2), 0.5, -0.5 / 0.8, 0.8).unwrap();
    let line = Clothoid::segment(first.end().unwrap().pose, 2.).unwrap();
    let last = Clothoid::new(line.end().unwrap().pose, 0., 0.35 / 1.2, 1.2).unwrap();
    let start = first.sample(0.).unwrap();
    let end = last.end().unwrap();
    let path = fit_g2_clc(start, end).unwrap();
    validate_alternative(&path, start, end, 3);
    for (arc, length) in path.segments().iter().zip([0.8, 2., 1.2]) {
        close(arc.length(), length, 1e-10);
    }
    assert_eq!(path.segments()[1].initial_curvature(), 0.);
    assert_eq!(path.segments()[1].curvature_rate(), 0.);
    for scale in [1e-6, 10., 1e6] {
        let angle = 0.7_f64;
        let transform = |s: CurveSample| {
            let p = s.pose.position;
            state(
                scale * (p.x * angle.cos() - p.y * angle.sin()),
                scale * (p.x * angle.sin() + p.y * angle.cos()),
                s.pose.heading + angle + TAU,
                s.curvature / scale,
            )
        };
        let a = transform(start);
        let b = transform(end);
        let fit = fit_g2_clc(a, b).unwrap();
        validate_alternative(&fit, a, b, 3);
        for (seg, original) in fit.segments().iter().zip(path.segments()) {
            close(seg.length() / scale, original.length(), 1e-9);
        }
    }
}

#[test]
fn alternative_invalid_and_infeasible_data() {
    use clothoid::{fit_g2_clc, fit_g2_two_arc};
    for fit in [fit_g2_two_arc, fit_g2_clc] {
        let start = state(0., 0., 0., 0.3);
        assert_eq!(fit(start, start), Err(Error::CoincidentEndpoints));
        assert_eq!(
            fit(start, state(1., 0., 0., f64::NAN)),
            Err(Error::NonFiniteInput)
        );
    }
    assert_eq!(
        fit_g2_clc(state(0., 0., 0., 0.), state(1., 0., 0., 0.)),
        Err(Error::NoConvergence)
    );
    assert_eq!(
        fit_g2_clc(state(0., 0., 0., 0.3), state(1., 0., 0., 0.3)),
        Err(Error::NoConvergence)
    );
}

#[test]
fn g2_fixed_outer_lengths_reconstruct_known_path() {
    use clothoid::{Clothoid, fit_g2_fixed_lengths};
    let lengths = [0.8, 1.5, 1.2];
    let first = Clothoid::new(
        Pose::new(1., -2., 0.25),
        0.3,
        (-0.5 - 0.3) / lengths[0],
        lengths[0],
    )
    .unwrap();
    let join = first.end().unwrap();
    let middle = Clothoid::new(
        join.pose,
        join.curvature,
        (0.2 - join.curvature) / lengths[1],
        lengths[1],
    )
    .unwrap();
    let join = middle.end().unwrap();
    let last = Clothoid::new(
        join.pose,
        join.curvature,
        (0.6 - join.curvature) / lengths[2],
        lengths[2],
    )
    .unwrap();
    let start = first.sample(0.).unwrap();
    let end = last.end().unwrap();
    let path = fit_g2_fixed_lengths(start, end, lengths[0], lengths[2]).unwrap();
    validate_alternative(&path.as_composite().unwrap(), start, end, 3);
    assert_eq!(path.segments()[0].length(), lengths[0]);
    assert_eq!(path.segments()[2].length(), lengths[2]);
    close(path.segments()[1].length(), lengths[1], 1e-10);
    for (actual, original) in path.segments().iter().zip([first, middle, last]) {
        close(
            actual.initial_curvature(),
            original.initial_curvature(),
            1e-10,
        );
        close(actual.curvature_rate(), original.curvature_rate(), 1e-10);
    }

    let angle = 0.7_f64;
    for scale in [1e-6, 1e6] {
        let transform = |s: CurveSample| {
            let p = s.pose.position;
            state(
                scale * (p.x * angle.cos() - p.y * angle.sin()),
                scale * (p.x * angle.sin() + p.y * angle.cos()),
                s.pose.heading + angle + TAU,
                s.curvature / scale,
            )
        };
        let (start, end) = (transform(start), transform(end));
        let fixed0 = lengths[0] * scale;
        let fixed1 = lengths[2] * scale;
        let curve = G2Curve::fit_fixed_lengths(start, end, fixed0, fixed1).unwrap();
        validate_alternative(&curve.as_composite().unwrap(), start, end, 3);
        assert_eq!(curve.segments()[0].length(), fixed0);
        assert_eq!(curve.segments()[2].length(), fixed1);
        close(curve.segments()[1].length() / scale, lengths[1], 1e-9);
    }
}

#[test]
fn g2_angle_heuristic_controls_and_validation() {
    use clothoid::{fit_g2_fixed_lengths, fit_g2_with_angle_limits};
    let start = state(0., 0., -0.4, 0.2);
    let end = state(1., 0., 0.6, -0.2);
    let default = fit_g2_with_angle_limits(start, end, 0., 0.).unwrap();
    assert_eq!(fit_g2(start, end).unwrap(), default);
    assert_eq!(
        fit_g2_with_angle_limits(start, end, -1., -1.).unwrap(),
        default
    );
    let tight = G2Curve::fit_with_angle_limits(start, end, 0.8, 0.1).unwrap();
    validate_alternative(&tight.as_composite().unwrap(), start, end, 3);
    assert!(
        tight.segments()[0].length() < default.segments()[0].length()
            || tight.segments()[2].length() < default.segments()[2].length()
    );
    assert_eq!(
        fit_g2_with_angle_limits(start, end, 9., 2.).unwrap(),
        fit_g2_with_angle_limits(start, end, TAU, std::f64::consts::FRAC_PI_4).unwrap()
    );
    assert_eq!(
        fit_g2_with_angle_limits(start, end, f64::NAN, 0.),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        fit_g2_fixed_lengths(start, end, -1., 0.2),
        Err(Error::NegativeLength)
    );
    assert_eq!(
        fit_g2_fixed_lengths(start, end, 0.2, 0.),
        Err(Error::ZeroLengthSegment { index: 2 })
    );
    assert_eq!(
        fit_g2_fixed_lengths(start, end, 0.2, f64::INFINITY),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        fit_g2_fixed_lengths(start, start, 0.2, 0.2),
        Err(Error::CoincidentEndpoints)
    );
    assert_eq!(
        fit_g2_fixed_lengths(state(0., 0., 0., 0.), state(1., 0., 0., 0.), 0.8, 0.6),
        Err(Error::NoConvergence)
    );
}
