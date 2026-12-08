use clothoid::{Biarc, BiarcSpline, Continuity, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}
fn verify(start: Pose, end: Pose, curve: &Biarc) {
    assert_eq!(curve.start(), start);
    let state = curve.end().unwrap();
    close(state.pose.position.x, end.position.x, 1e-9);
    close(state.pose.position.y, end.position.y, 1e-9);
    let angle = state.pose.heading - end.heading;
    assert!(angle.sin().abs() < 1e-10 && angle.cos() > 0.);
    assert_eq!(curve.arcs()[0].end().unwrap().pose, curve.arcs()[1].start());
    assert!(curve.arcs().iter().all(|a| a.curvature_rate() == 0.));
}

#[test]
fn line_and_circle_biarcs() {
    let line = Biarc::fit_g1(Pose::default(), Pose::new(4., 0., 0.)).unwrap();
    close(line.length(), 4., 1e-14);
    assert!(line.arcs().iter().all(|a| a.initial_curvature() == 0.));
    let circle = Biarc::fit_g1(Pose::default(), Pose::new(2., 2., FRAC_PI_2)).unwrap();
    close(circle.length(), PI, 1e-12);
    for a in circle.arcs() {
        close(a.initial_curvature(), 0.5, 1e-12);
    }
}

#[test]
fn ordinary_angle_grid() {
    for i in -8..=8 {
        for j in -8..=8 {
            let start = Pose::new(0., 0., i as f64 * 0.35);
            let end = Pose::new(1., 0., j as f64 * 0.35);
            let curve = Biarc::fit_g1(start, end).unwrap();
            verify(start, end, &curve);
        }
    }
    assert_eq!(
        Biarc::fit_g1(Pose::default(), Pose::default()),
        Err(Error::CoincidentEndpoints)
    );
}

#[test]
fn biarc_spline_waypoints() {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.3),
        Point::new(2., 0.8),
        Point::new(3., 0.2),
    ];
    let spline = BiarcSpline::interpolate(&points).unwrap();
    assert_eq!(spline.as_composite().continuity(), Continuity::G1);
    assert_eq!(spline.as_composite().segments().len(), 6);
    for (&s, p) in spline.waypoint_parameters().iter().zip(points) {
        let state = spline.sample(s).unwrap();
        close(state.pose.position.x, p.x, 1e-10);
        close(state.pose.position.y, p.y, 1e-10);
    }
}
