use clothoid::{Clothoid, Continuity, Error, Point, PolyLine, Pose};
use std::f64::consts::PI;

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}

#[test]
fn polyline_geometry_and_queries() {
    let points = [
        Point::new(0., 0.),
        Point::new(2., 0.),
        Point::new(2., 1.),
        Point::new(4., 1.),
    ];
    let line = PolyLine::from_points(&points).unwrap();
    assert_eq!(line.vertices(), &points);
    assert_eq!(line.as_composite().continuity(), Continuity::G0);
    close(line.length(), 5., 1e-14);
    assert_eq!(line.sample(2.5).unwrap().pose.position, Point::new(2., 0.5));
    let q = line.project(Point::new(1., -0.5)).unwrap();
    close(q.s, 1., 1e-14);
    close(q.distance, 0.5, 1e-14);
    let crossing = PolyLine::from_points(&[Point::new(1., -1.), Point::new(1., 1.)]).unwrap();
    let hits = line.intersections(&crossing).unwrap();
    assert_eq!(hits.len(), 1);
    close(hits[0].s, 1., 1e-14);
    close(hits[0].other_s, 1., 1e-14);
    let bounds = line.bounding_box().unwrap();
    close(bounds.min().x, 0., 1e-12);
    close(bounds.min().y, 0., 1e-12);
    close(bounds.max().x, 4., 1e-12);
    close(bounds.max().y, 1., 1e-12);
    let trimmed = line.trimmed(1., 4.).unwrap();
    close(trimmed.length(), 3., 1e-14);
    assert_eq!(
        trimmed.vertices(),
        &[
            Point::new(1., 0.),
            Point::new(2., 0.),
            Point::new(2., 1.),
            Point::new(3., 1.)
        ]
    );
    let rev = line.reversed().unwrap();
    for i in 0..=20 {
        let s = i as f64 / 4.;
        let a = line.sample(s).unwrap().pose.position;
        let b = rev.sample(5. - s).unwrap().pose.position;
        close(a.x, b.x, 1e-13);
        close(a.y, b.y, 1e-13);
    }
    let scaled = line
        .scaled(2., Point::default())
        .unwrap()
        .translated(1., 2.)
        .unwrap();
    close(scaled.length(), 10., 1e-13);
    assert_eq!(scaled.vertices()[0], Point::new(1., 2.));
}

#[test]
fn polyline_approximation_with_spatial_bound() {
    for c in [
        Clothoid::segment(Pose::default(), 3.).unwrap(),
        Clothoid::circle_arc(Pose::default(), 0.5, 6. * PI).unwrap(),
        Clothoid::new(Pose::new(0.5, -0.2, 0.3), -0.5, 0.4, 6.).unwrap(),
    ] {
        let tolerance = 1e-3;
        let line = PolyLine::from_clothoid(&c, tolerance).unwrap();
        assert!(line.length() <= c.length() + 1e-12);
        for i in 0..=1000 {
            let s = c.length() * i as f64 / 1000.;
            let q = c.position_at(s).unwrap();
            assert!(line.distance_to(q).unwrap() <= tolerance + 1e-10);
        }
        let (a, b) = c.split_at(0.5 * c.length()).unwrap();
        let list = clothoid::CompositeCurve::new([a, b], Continuity::G2).unwrap();
        let p = PolyLine::from_composite(&list, tolerance).unwrap();
        assert!(p.vertices().contains(&a.end().unwrap().pose.position));
    }
    assert_eq!(
        PolyLine::from_points(&[Point::default()]),
        Err(Error::InsufficientPoints)
    );
    assert_eq!(
        PolyLine::from_points(&[Point::default(), Point::default()]),
        Err(Error::CoincidentEndpoints)
    );
    let line = Clothoid::segment(Pose::default(), 1.).unwrap();
    assert_eq!(
        PolyLine::from_clothoid(&line, 0.),
        Err(Error::InvalidTolerance)
    );
}
