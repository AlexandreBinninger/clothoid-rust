use clothoid::{Clothoid, CompositeCurve, Continuity, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}

#[test]
fn segment_projection_and_boundaries() {
    let l = Clothoid::segment(Pose::default(), 3.).unwrap();
    let p = l.project(Point::new(1., 2.)).unwrap();
    close(p.s, 1., 1e-14);
    close(p.distance, 2., 1e-14);
    close(p.lateral, 2., 1e-14);
    let p = l.project(Point::new(4., -2.)).unwrap();
    close(p.s, 3., 1e-14);
    close(p.distance, 5_f64.sqrt(), 1e-14);
    close(p.lateral, -2., 1e-14);
    assert_eq!(
        l.project(Point::new(f64::NAN, 0.)),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        l.project_with_tolerance(Point::default(), 0.),
        Err(Error::InvalidTolerance)
    );
}

#[test]
fn analytic_circle_projection() {
    for sign in [-1., 1.] {
        let c = Clothoid::circle_arc(Pose::default(), sign * 0.5, 4. * TAU).unwrap();
        let p = c.project(Point::new(3., sign * 2.)).unwrap();
        close(p.distance, 1., 1e-13);
        close(p.s, PI, 1e-13);
        close(p.point.x, 2., 1e-13);
        close(p.point.y, sign * 2., 1e-13);
        close(
            c.project(Point::new(0., sign * 2.)).unwrap().distance,
            2.,
            1e-13,
        );
    }
    let c = Clothoid::circle_arc(Pose::default(), 1., FRAC_PI_2).unwrap();
    let p = c.project(Point::new(-2., 1.)).unwrap();
    close(p.s, 0., 1e-14);
}

#[test]
fn exact_normal_projection() {
    let c = Clothoid::new(Pose::new(1., 2., 0.3), -0.2, 0.15, 5.).unwrap();
    for s in [0.2, 1., 2.3, 4.5] {
        let query = c.offset_position_at(s, 0.1).unwrap();
        let p = c.project(query).unwrap();
        close(p.s, s, 1e-7);
        close(p.distance, 0.1, 1e-12);
        close(p.lateral, 0.1, 1e-12);
    }
}

#[test]
fn global_projection_matches_dense_reference() {
    let c = Clothoid::new(Pose::new(0.3, -0.25, 0.7), -1.4, 0.7, 15.).unwrap();
    for q in [
        Point::new(0., 0.),
        Point::new(2., 1.),
        Point::new(-1., 3.),
        Point::new(5., -1.),
    ] {
        let p = c.project(q).unwrap();
        let dense = (0..=20_000)
            .map(|i| {
                let s = c.length() * i as f64 / 20_000.;
                let x = c.position_at(s).unwrap();
                (q.x - x.x).hypot(q.y - x.y)
            })
            .fold(f64::INFINITY, f64::min);
        assert!(p.distance <= dense + 1e-10, "{p:?} vs {dense}");
        assert!(dense - p.distance < 1e-5);
    }
}

#[test]
fn composite_projection_uses_global_parameter() {
    let line = Clothoid::segment(Pose::default(), 2.).unwrap();
    let arc = Clothoid::circle_arc(line.end().unwrap().pose, 0.5, PI).unwrap();
    let list = CompositeCurve::new([line, arc], Continuity::G1).unwrap();
    let query = arc.offset_position_at(1.2, -0.3).unwrap();
    let p = list.project(query).unwrap();
    close(p.s, 3.2, 1e-12);
    close(p.distance, 0.3, 1e-12);
}
