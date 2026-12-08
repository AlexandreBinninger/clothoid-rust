use clothoid::{Clothoid, CompositeCurve, Continuity, CurveSample, Error, Pose, fit_g2};
use std::f64::consts::FRAC_PI_2;

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}

#[test]
fn validates_requested_continuity() {
    let a = Clothoid::segment(Pose::default(), 1.0).unwrap();
    let corner = Clothoid::segment(Pose::new(1.0, 0.0, FRAC_PI_2), 1.0).unwrap();
    assert!(CompositeCurve::new([a, corner], Continuity::G0).is_ok());
    assert_eq!(
        CompositeCurve::new([a, corner], Continuity::G1),
        Err(Error::DiscontinuousJoin { index: 1 })
    );

    let arc = Clothoid::circle_arc(Pose::new(1.0, 0.0, 0.0), 0.5, 1.0).unwrap();
    assert!(CompositeCurve::new([a, arc], Continuity::G1).is_ok());
    assert_eq!(
        CompositeCurve::new([a, arc], Continuity::G2),
        Err(Error::DiscontinuousJoin { index: 1 })
    );

    let disconnected = Clothoid::segment(Pose::new(2.0, 0.0, 0.0), 1.0).unwrap();
    assert_eq!(
        CompositeCurve::new([a, disconnected], Continuity::G0),
        Err(Error::DiscontinuousJoin { index: 1 })
    );
}

#[test]
fn global_arc_length_index_and_reversal() {
    let mut segments = Vec::new();
    let mut state = CurveSample {
        pose: Pose::new(0.0, 0.0, 0.2),
        curvature: -0.1,
    };
    for (rate, length) in [(0.2, 1.0), (-0.5, 2.0), (0.3, 4.0)] {
        let segment = Clothoid::new(state.pose, state.curvature, rate, length).unwrap();
        state = segment.end().unwrap();
        segments.push(segment);
    }
    let curve = CompositeCurve::new(segments.clone(), Continuity::G2).unwrap();
    assert_eq!(curve.segment_ends(), &[1.0, 3.0, 7.0]);
    assert_eq!(curve.locate(0.0), Ok((0, 0.0)));
    assert_eq!(curve.locate(1.0), Ok((0, 1.0)));
    assert_eq!(curve.locate(1.5), Ok((1, 0.5)));
    assert_eq!(curve.locate(7.0), Ok((2, 4.0)));
    assert_eq!(curve.sample(1.0).unwrap(), segments[0].end().unwrap());
    assert_eq!(curve.sample(2.5).unwrap(), segments[1].sample(1.5).unwrap());
    let reverse = curve.reversed().unwrap();
    for i in 0..=100 {
        let s = 7.0 * i as f64 / 100.0;
        let a = curve.sample(s).unwrap();
        let b = reverse.sample(7.0 - s).unwrap();
        close(a.pose.position.x, b.pose.position.x, 1e-12);
        close(a.pose.position.y, b.pose.position.y, 1e-12);
        close(a.curvature, -b.curvature, 1e-12);
    }
}

#[test]
fn invalid_list_or_parameter() {
    assert_eq!(
        CompositeCurve::new([], Continuity::G2),
        Err(Error::EmptyCurve)
    );
    let zero = Clothoid::segment(Pose::default(), 0.0).unwrap();
    assert_eq!(
        CompositeCurve::new([zero], Continuity::G2),
        Err(Error::ZeroLengthSegment { index: 0 })
    );
    let line = Clothoid::segment(Pose::default(), 1.0).unwrap();
    let curve = CompositeCurve::new([line], Continuity::G2).unwrap();
    assert_eq!(curve.sample(-1.0), Err(Error::ParameterOutOfRange));
    assert_eq!(curve.sample(1.1), Err(Error::ParameterOutOfRange));
    assert_eq!(curve.sample(f64::NAN), Err(Error::NonFiniteInput));
    assert!(!curve.is_closed(Continuity::G0).unwrap());
    let a = Clothoid::segment(Pose::default(), 1e16).unwrap();
    let b = Clothoid::segment(Pose::new(1e16, 0.0, 0.0), 1.0).unwrap();
    assert_eq!(
        CompositeCurve::new([a, b], Continuity::G2),
        Err(Error::NumericalRange)
    );
}

#[test]
fn conversion_from_g2_curve() {
    let curve = fit_g2(
        CurveSample {
            pose: Pose::default(),
            curvature: 0.0,
        },
        CurveSample {
            pose: Pose::new(2.0, 1.0, 0.7),
            curvature: 0.0,
        },
    )
    .unwrap();
    let composite = CompositeCurve::from_g2(&curve).unwrap();
    close(composite.length(), curve.length(), 1e-14);
    for i in 0..=10 {
        let s = curve.length() * i as f64 / 10.0;
        assert_eq!(composite.sample(s).unwrap(), curve.sample(s).unwrap());
    }
}

#[test]
fn shared_arc_length_interface() {
    use clothoid::{ArcLengthCurve, ClothoidSpline, Point};
    let line = Clothoid::segment(Pose::default(), 2.0).unwrap();
    let composite = CompositeCurve::new([line], Continuity::G2).unwrap();
    let spline = ClothoidSpline::interpolate(&[Point::default(), Point::new(2.0, 0.0)]).unwrap();
    let g2 = fit_g2(
        CurveSample {
            pose: Pose::default(),
            curvature: 0.0,
        },
        CurveSample {
            pose: Pose::new(2.0, 0.0, 0.0),
            curvature: 0.0,
        },
    )
    .unwrap();
    for curve in [&line as &dyn ArcLengthCurve, &composite, &spline, &g2] {
        close(curve.length(), 2.0, 1e-12);
        close(curve.position_at(1.0).unwrap().x, 1.0, 1e-12);
        close(curve.curvature_at(1.0).unwrap(), 0.0, 1e-12);
    }
}
