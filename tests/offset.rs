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

#[test]
fn offset_projection_uses_own_arc_length_and_normal() {
    for (k, dk, length, d) in [
        (-0.2, 0.15, 4., 0.3),
        (0.6, 0.15, 2., 2.),
        (-0.6, -0.15, 2., -2.),
        (0.5, 0., 2., 3.),
        (0., 0., 3., 0.5),
    ] {
        let base = Clothoid::new(Pose::new(0.2, -0.3, 0.4), k, dk, length).unwrap();
        let offset = base.offset(d).unwrap();
        for base_s in [0.2 * length, 0.65 * length] {
            let s = offset.offset_parameter(base_s).unwrap();
            close(offset.base_parameter(s).unwrap(), base_s, 2e-14 * length);
            let sample = offset.sample(s).unwrap();
            let p = sample.pose.position;
            let n = sample.normal();
            let q = Point::new(p.x + 0.02 * n.x, p.y + 0.02 * n.y);
            for projection in [
                offset.project(q).unwrap(),
                offset.project_with_tolerance(q, 1e-11).unwrap(),
            ] {
                close(projection.s, s, 1e-7);
                close(projection.distance, 0.02, 1e-11);
                close(projection.lateral, 0.02, 1e-11);
                close(
                    projection.point.x,
                    offset.position_at(projection.s).unwrap().x,
                    1e-13,
                );
                close(
                    projection.point.y,
                    offset.position_at(projection.s).unwrap().y,
                    1e-13,
                );
            }
        }
    }
}

#[test]
fn offset_intersection_known_crossing_and_overlap() {
    let a = Clothoid::new(Pose::new(0.2, -0.4, 0.3), -0.2, 0.3, 4.).unwrap();
    let b = Clothoid::new(Pose::new(0.1, 0.2, 1.6), 0.6, 0.1, 3.).unwrap();
    let (da, db) = (0.2, 2.);
    let (sa, sb) = (1.5, 1.2);
    let p = a.offset_position_at(sa, da).unwrap();
    let q = b.offset_position_at(sb, db).unwrap();
    let b = b.translated(p.x - q.x, p.y - q.y).unwrap();
    let (oa, ob) = (a.offset(da).unwrap(), b.offset(db).unwrap());
    let (s, t) = (
        oa.offset_parameter(sa).unwrap(),
        ob.offset_parameter(sb).unwrap(),
    );
    let hits = oa.intersections(&ob).unwrap();
    assert!(
        hits.iter()
            .any(|h| (h.s - s).abs() < 1e-8 && (h.other_s - t).abs() < 1e-8),
        "{hits:?}"
    );
    for h in hits {
        let p = oa.position_at(h.s).unwrap();
        let q = ob.position_at(h.other_s).unwrap();
        assert!((p.x - q.x).hypot(p.y - q.y) < 1e-8);
    }
    let trimmed = a.trimmed(0.5, 3.).unwrap().offset(da).unwrap();
    assert_eq!(
        oa.intersections(&trimmed),
        Err(Error::NonIsolatedIntersection)
    );
    let reversed = a.reversed().unwrap().offset(-da).unwrap();
    // Exact reverse has the same locus; reversal may perturb the
    // floating-point curvature law by one ulp.
    assert_eq!(
        oa.intersections(&reversed),
        Err(Error::NonIsolatedIntersection)
    );
}

#[test]
fn composite_offset_queries_use_global_parameters() {
    let c = Clothoid::new(Pose::default(), 0.1, 0.1, 4.).unwrap();
    let (a, b) = c.split_at(2.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();
    let offset = list.offset(-0.3).unwrap();
    let s = offset.segment_ends()[0];
    assert_eq!(offset.base_parameter(s).unwrap(), 2.);
    assert_eq!(offset.offset_parameter(2.).unwrap(), s);
    for base_s in [0., 0.4, 1.2, 2.3, 3.8, 4.] {
        close(
            offset
                .base_parameter(offset.offset_parameter(base_s).unwrap())
                .unwrap(),
            base_s,
            1e-14,
        );
    }
    let state = offset.sample(s).unwrap();
    let p = state.pose.position;
    let n = state.normal();
    let q = Point::new(p.x + 0.1 * n.x, p.y + 0.1 * n.y);
    let projection = offset.project(q).unwrap();
    close(projection.s, s, 1e-7);
    close(projection.distance, 0.1, 1e-11);
    let line = Clothoid::segment(
        Pose::new(p.x - n.x, p.y - n.y, state.pose.heading + PI / 2.),
        2.,
    )
    .unwrap();
    let other = CompositeCurve::new([line], Continuity::G1)
        .unwrap()
        .offset(0.)
        .unwrap();
    let hits = offset.intersections(&other).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    close(hits[0].s, s, 1e-8);
    close(hits[0].other_s, 1., 1e-8);
}

#[test]
fn offset_circle_line_and_invalid_queries() {
    let base = Clothoid::circle_arc(Pose::default(), 0.5, 4. * PI).unwrap();
    let circle = base.offset(3.).unwrap(); // radius one, reversed tangent
    let crossing = Clothoid::segment(Pose::new(-2., 2., 0.), 4.)
        .unwrap()
        .offset(0.)
        .unwrap();
    let hits = circle.intersections(&crossing).unwrap();
    assert_eq!(hits.len(), 2, "{hits:?}");
    for hit in hits {
        close(hit.point.x.abs(), 1., 1e-12);
        close(hit.point.y, 2., 1e-12);
    }
    let tangent = Clothoid::segment(Pose::new(-2., 3., 0.), 4.)
        .unwrap()
        .offset(0.)
        .unwrap();
    // Start and end are distinct visits to the same tangential contact.
    let hits = circle.intersections(&tangent).unwrap();
    assert_eq!(hits.len(), 2, "{hits:?}");
    close(hits[0].s, 0., 1e-12);
    close(hits[1].s, circle.length(), 1e-12);
    assert_eq!(
        circle.project(Point::new(f64::NAN, 0.)),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        circle.intersections_with_tolerance(&crossing, 0.),
        Err(Error::InvalidTolerance)
    );
}
