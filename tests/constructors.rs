use clothoid::{Biarc, Clothoid, CompositeCurve, Continuity, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}
fn point(a: Point, b: Point, tol: f64) {
    close(a.x, b.x, tol);
    close(a.y, b.y, tol);
}

#[test]
fn line_and_circle_constructors() {
    let start = Point::new(0., 0.);
    let end = Point::new(3., 4.);
    let line = Clothoid::segment_between(start, end).unwrap();
    close(line.length(), 5., 1e-14);
    point(line.end().unwrap().pose.position, end, 1e-14);
    for sign in [-1., 1.] {
        let end = Point::new(1., sign);
        let curve = Clothoid::fit_circle_g1(Pose::new(0., 0., TAU), end).unwrap();
        close(curve.length(), FRAC_PI_2, 1e-14);
        close(curve.initial_curvature(), sign, 1e-14);
        point(curve.end().unwrap().pose.position, end, 1e-14);
        for turn in [0.2, 1., 2., 3., 4., 5.5, 6.] {
            let c =
                Clothoid::circle_arc(Pose::new(0.4, -0.6, 0.7), sign * 0.7, turn / 0.7).unwrap();
            for fraction in [0.1, 0.5, 0.9] {
                let m = c.position_at(c.length() * fraction).unwrap();
                let p = c.end().unwrap().pose.position;
                let fit = Clothoid::fit_circle_three_points(c.start().position, m, p).unwrap();
                close(fit.length(), c.length(), 1e-11);
                close(fit.initial_curvature(), c.initial_curvature(), 1e-11);
                point(fit.position_at(c.length() * fraction).unwrap(), m, 1e-11);
            }
        }
    }
    assert_eq!(
        Clothoid::fit_circle_g1(Pose::default(), Point::new(-1., 0.)),
        Err(Error::NoConvergence)
    );
    assert_eq!(
        Clothoid::segment_between(start, start),
        Err(Error::CoincidentEndpoints)
    );
    let collinear =
        Clothoid::fit_circle_three_points(start, Point::new(1., 0.), Point::new(2., 0.)).unwrap();
    close(collinear.initial_curvature(), 0., 1e-14);
    assert!(
        Clothoid::fit_circle_three_points(start, Point::new(2., 0.), Point::new(1., 0.)).is_err()
    );
}

#[test]
fn biarc_three_points_and_stationarity() {
    for points in [
        [Point::new(0., 0.), Point::new(1., 0.), Point::new(2., 0.)],
        [Point::new(0., 0.), Point::new(1., 0.3), Point::new(2., 1.1)],
        [
            Point::new(0., 0.),
            Point::new(2., 0.),
            Point::new(2.3, -0.4),
        ],
        [Point::new(0., 0.), Point::new(1., 1.), Point::new(0., 2.)],
        [Point::new(0., 0.), Point::new(1., 0.), Point::new(0., 0.)],
    ] {
        let c = Biarc::fit_three_points(points[0], points[1], points[2]).unwrap();
        point(
            c.sample(c.join_parameter()).unwrap().pose.position,
            points[1],
            1e-11,
        );
        point(c.end().unwrap().pose.position, points[2], 1e-11);
        let [a, b] = c.arcs();
        assert_eq!(a.end().unwrap().pose, b.start());
        let ha = (a.initial_curvature() * a.length()).abs() / 2.;
        let hb = (b.initial_curvature() * b.length()).abs() / 2.;
        let da = (points[0].x - points[1].x).hypot(points[0].y - points[1].y);
        let db = (points[1].x - points[2].x).hypot(points[1].y - points[2].y);
        close(
            (ha.sin() + ha * ha.cos()) / da,
            (hb.sin() + hb * hb.cos()) / db,
            1e-10,
        );
    }
}

#[test]
fn forward_recovers_known_curves_and_scales() {
    for (k, dk, l) in [
        (0., 0., 2.),
        (0.5, 0., 2.),
        (-0.3, 0.2, 2.5),
        (0.2, -0.35, 1.8),
        (0., 0.4, 2.1),
        (-0.7, 0.25, 1.5),
    ] {
        for scale in [0.1, 1., 10.] {
            let start = Pose::new(0.3, -0.2, 1.1);
            let curve = Clothoid::new(start, k / scale, dk / (scale * scale), l * scale).unwrap();
            let end = curve.end().unwrap().pose.position;
            let fit = Clothoid::fit_forward(start, k / scale, end)
                .unwrap_or_else(|e| panic!("k={k} dk={dk} l={l} scale={scale}: {e}"));
            assert_eq!(fit.initial_curvature(), k / scale);
            close(fit.length(), l * scale, 1e-10 * scale);
            close(
                fit.curvature_rate(),
                dk / (scale * scale),
                1e-10 / (scale * scale),
            );
            point(fit.end().unwrap().pose.position, end, 1e-10 * scale);
        }
    }
    assert_eq!(
        Clothoid::fit_forward(Pose::default(), 0., Point::default()),
        Err(Error::CoincidentEndpoints)
    );
    assert_eq!(
        Clothoid::fit_forward(Pose::default(), f64::NAN, Point::new(1., 0.)),
        Err(Error::NonFiniteInput)
    );
    assert!(Clothoid::fit_forward(Pose::default(), 100., Point::new(1., 0.)).is_err());
}

#[test]
fn g1_waypoint_interpolation_open_closed_and_explicit() {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.3),
        Point::new(2., 1.1),
        Point::new(3., 0.2),
    ];
    let c = CompositeCurve::interpolate_g1(&points).unwrap();
    assert_eq!(c.continuity(), Continuity::G1);
    assert_eq!(c.segments().len(), points.len() - 1);
    for (&s, &p) in c.segment_ends().iter().zip(&points[1..]) {
        point(c.sample(s).unwrap().pose.position, p, 1e-10);
    }
    let closed: Vec<_> = (0..=8)
        .map(|i| {
            let t = 2. * PI * (i % 8) as f64 / 8.;
            Point::new(t.cos(), t.sin())
        })
        .collect();
    let c = CompositeCurve::interpolate_g1(&closed).unwrap();
    assert!(c.is_closed(Continuity::G1).unwrap());
    close(c.length(), TAU, 1e-10);
    for s in c.segments() {
        close(s.initial_curvature(), 1., 1e-10);
    }
    let poses = [
        Pose::new(0., 0., 0.3),
        Pose::new(1., 1., 0.6),
        Pose::new(2., 1., -0.4),
    ];
    let c = CompositeCurve::from_g1_poses(&poses).unwrap();
    for (seg, p) in c.segments().iter().zip(poses) {
        assert_eq!(seg.start(), p);
    }
    assert_eq!(
        CompositeCurve::interpolate_g1(&[points[0], points[0]]),
        Err(Error::CoincidentEndpoints)
    );
}
