use clothoid::{Clothoid, CompositeCurve, Continuity, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}
fn verify(a: &Clothoid, b: &Clothoid, hits: &[clothoid::Intersection], tol: f64) {
    for h in hits {
        let p = a.position_at(h.s).unwrap();
        let q = b.position_at(h.other_s).unwrap();
        assert!((p.x - q.x).hypot(p.y - q.y) <= tol, "{h:?}");
    }
}

#[test]
fn line_intersections_and_overlap() {
    let a = Clothoid::segment(Pose::default(), 4.).unwrap();
    let b = Clothoid::segment(Pose::new(2., -1., FRAC_PI_2), 3.).unwrap();
    let h = a.intersections(&b).unwrap();
    assert_eq!(h.len(), 1);
    close(h[0].s, 2., 1e-14);
    close(h[0].other_s, 1., 1e-14);
    let parallel = Clothoid::segment(Pose::new(0., 1., 0.), 4.).unwrap();
    assert!(a.intersections(&parallel).unwrap().is_empty());
    let overlap = Clothoid::segment(Pose::new(2., 0., 0.), 3.).unwrap();
    assert_eq!(
        a.intersections(&overlap),
        Err(Error::NonIsolatedIntersection)
    );
    let adjacent = Clothoid::segment(Pose::new(4., 0., 0.), 3.).unwrap();
    let h = a.intersections(&adjacent).unwrap();
    assert_eq!(h.len(), 1);
    close(h[0].s, 4., 1e-14);
}

#[test]
fn circle_line_crossing_and_tangency() {
    let c = Clothoid::circle_arc(Pose::default(), 1., TAU).unwrap();
    let line = Clothoid::segment(Pose::new(-2., 1., 0.), 4.).unwrap();
    let h = c.intersections(&line).unwrap();
    assert_eq!(h.len(), 2);
    close(h[0].s, FRAC_PI_2, 1e-12);
    close(h[1].s, 3. * FRAC_PI_2, 1e-12);
    verify(&c, &line, &h, 1e-10);
    let tangent = Clothoid::segment(Pose::new(-2., 2., 0.), 4.).unwrap();
    let h = c.intersections(&tangent).unwrap();
    assert_eq!(h.len(), 1, "{h:?}");
    close(h[0].s, PI, 1e-10);
    let multi = Clothoid::circle_arc(Pose::default(), 1., 3. * TAU).unwrap();
    assert_eq!(multi.intersections(&line).unwrap().len(), 6);
}

#[test]
fn circle_circle_intersections() {
    let a = Clothoid::circle_arc(Pose::new(0., -1., 0.), 1., TAU).unwrap();
    let b = Clothoid::circle_arc(Pose::new(1., -1., 0.), 1., TAU).unwrap();
    let hits = a.intersections(&b).unwrap();
    assert_eq!(hits.len(), 2, "{hits:?}");
    verify(&a, &b, &hits, 1e-10);
    for h in hits {
        close(h.point.x, 0.5, 1e-10);
        close(h.point.y.abs(), 3_f64.sqrt() / 2., 1e-10);
    }
    let tangent = Clothoid::circle_arc(Pose::new(2., -1., 0.), 1., TAU).unwrap();
    let h = a.intersections(&tangent).unwrap();
    assert_eq!(h.len(), 1, "{h:?}");
    close(h[0].point.x, 1., 1e-10);
    let overlap = a.trimmed(0.1, 1.0).unwrap();
    assert_eq!(
        a.intersections(&overlap),
        Err(Error::NonIsolatedIntersection)
    );
    let left = a.trimmed(0., 1.).unwrap();
    let right = a.trimmed(1., 2.).unwrap();
    let h = left.intersections(&right).unwrap();
    assert_eq!(h.len(), 1, "{h:?}");
}

fn through(p: Point, heading: f64, k: f64, dk: f64, t: f64, length: f64) -> Clothoid {
    let back = Clothoid::new(
        Pose {
            position: p,
            heading: heading + PI,
        },
        -k,
        dk,
        t,
    )
    .unwrap()
    .reversed()
    .unwrap();
    Clothoid::new(back.start(), back.initial_curvature(), dk, length).unwrap()
}

#[test]
fn transverse_clothoid_clothoid_intersection() {
    let a = Clothoid::new(Pose::default(), -0.1, 0.2, 4.).unwrap();
    let s = 2.0;
    let p = a.sample(s).unwrap();
    let b = through(p.pose.position, p.pose.heading + 1.1, 0.3, -0.2, 1.2, 3.0);
    let hits = a.intersections(&b).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    close(hits[0].s, s, 1e-9);
    close(hits[0].other_s, 1.2, 1e-9);
    verify(&a, &b, &hits, 1e-9);
}

#[test]
fn tangential_clothoid_contact() {
    let a = Clothoid::new(Pose::default(), 0.1, 0.1, 3.).unwrap();
    let s = 1.5;
    let p = a.sample(s).unwrap();
    let b = through(
        p.pose.position,
        p.pose.heading,
        p.curvature + 0.5,
        0.05,
        1.5,
        3.0,
    );
    let hits = a.intersections_with_tolerance(&b, 1e-9).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    close(hits[0].s, s, 1e-4);
    close(hits[0].other_s, 1.5, 1e-4);
    verify(&a, &b, &hits, 1e-9);
}

#[test]
fn composite_join_deduplication() {
    let line = Clothoid::segment(Pose::default(), 4.).unwrap();
    let (a, b) = line.split_at(2.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();
    let cross = Clothoid::segment(Pose::new(2., -1., FRAC_PI_2), 2.).unwrap();
    let other = CompositeCurve::new([cross], Continuity::G2).unwrap();
    let hits = list.intersections(&other).unwrap();
    assert_eq!(hits.len(), 1);
    close(hits[0].s, 2., 1e-14);
    close(hits[0].other_s, 1., 1e-14);
}

#[test]
fn trimmed_spiral_overlap_is_detected() {
    let c = Clothoid::new(Pose::new(0., 0., 0.25), -0.2, 0.3, 5.).unwrap();
    let a = c.trimmed(0.3, 3.5).unwrap();
    let b = c.trimmed(2., 4.5).unwrap();
    assert_eq!(a.intersections(&b), Err(Error::NonIsolatedIntersection));
    assert_eq!(
        a.intersections(&b.reversed().unwrap()),
        Err(Error::NonIsolatedIntersection)
    );
}
