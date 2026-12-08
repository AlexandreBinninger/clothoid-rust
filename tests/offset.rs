use clothoid::{Clothoid, CompositeCurve, Continuity, Error, Point, Pose};
use std::f64::consts::PI;

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}

#[test]
fn line_and_circle_offsets() {
    let l = Clothoid::segment(Pose::default(), 3.).unwrap();
    let o = l.offset(2.).unwrap();
    assert_eq!(o.length(), 3.);
    assert_eq!(o.position_at(1.).unwrap(), Point::new(1., 2.));
    let c = Clothoid::circle_arc(Pose::default(), 0.5, PI).unwrap();
    let inner = c.offset(1.).unwrap();
    close(inner.length(), PI / 2., 1e-14);
    let end = inner.sample(inner.length()).unwrap();
    close(end.pose.position.x, 1., 1e-14);
    close(end.pose.position.y, 2., 1e-14);
    close(end.curvature, 1., 1e-14);
    let outer = c.offset(-1.).unwrap();
    close(outer.length(), 1.5 * PI, 1e-14);
    close(outer.sample(0.).unwrap().curvature, 1. / 3., 1e-14);
    let through = c.offset(3.).unwrap();
    close(through.length(), PI / 2., 1e-14);
    close(through.sample(0.).unwrap().tangent().x, -1., 1e-14);
    close(through.sample(0.).unwrap().curvature, 1., 1e-14);
    assert_eq!(c.offset(2.), Err(Error::SingularOffset));
    assert_eq!(c.offset_position_at(0., 2.).unwrap(), Point::new(0., 2.));
}

#[test]
fn regular_offset_arc_length_and_bounding_box() {
    let c = Clothoid::new(Pose::new(1., -2., 0.7), -0.2, 0.3, 5.).unwrap();
    let d = 0.25;
    let o = c.offset(d).unwrap();
    let expected =
        c.length() * (1. - d * (c.initial_curvature() + c.curvature_at(c.length()).unwrap()) / 2.);
    close(o.length(), expected, 1e-14);
    let bounds = o.bounding_box().unwrap();
    for i in 1..100 {
        let s = o.length() * i as f64 / 100.;
        let h = 1e-5;
        let a = o.position_at(s - h).unwrap();
        let b = o.position_at(s + h).unwrap();
        let sample = o.sample(s).unwrap();
        close((b.x - a.x) / (2. * h), sample.tangent().x, 1e-8);
        close((b.y - a.y) / (2. * h), sample.tangent().y, 1e-8);
        assert!(bounds.contains(sample.pose.position));
    }
    assert_eq!(c.offset(1.), Err(Error::SingularOffset));
}

#[test]
fn composite_offset() {
    let c = Clothoid::new(Pose::default(), 0.1, 0.1, 5.).unwrap();
    let (a, b) = c.split_at(2.).unwrap();
    let composite = CompositeCurve::new([a, b], Continuity::G2).unwrap();
    let offset = composite.offset(-0.3).unwrap();
    let ref_ = c.offset(-0.3).unwrap();
    close(offset.length(), ref_.length(), 1e-13);
    for i in 0..100 {
        let s = offset.length() * i as f64 / 100.;
        let a = offset.position_at(s).unwrap();
        let b = ref_.position_at(s).unwrap();
        close(a.x, b.x, 1e-12);
        close(a.y, b.y, 1e-12);
    }
}

#[test]
fn corner_offsets_are_rejected() {
    let a = Clothoid::segment(Pose::default(), 1.).unwrap();
    let b = Clothoid::segment(Pose::new(1., 0., PI / 2.), 1.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G0).unwrap();
    assert_eq!(list.offset(0.1), Err(Error::DiscontinuousJoin { index: 1 }));
    let near = Clothoid::circle_arc(Pose::default(), 0.3, 1.).unwrap();
    assert_eq!(near.offset(1. / 0.3), Err(Error::SingularOffset));
}
