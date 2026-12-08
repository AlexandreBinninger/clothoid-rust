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
