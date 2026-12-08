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

#[test]
fn singular_offset_geometry_and_parameter_maps() {
    use clothoid::ArcLengthCurve;
    for sign in [-1., 1.] {
        let base = Clothoid::new(Pose::new(0.4, -0.2, 0.3), 0., sign, 2.).unwrap();
        let d = sign;
        assert_eq!(base.offset(d), Err(Error::SingularOffset));
        let path = base.offset_with_cusps(d).unwrap();
        assert_eq!(path.segments().len(), 2);
        assert_eq!(path.singular_parameters(), &[0.5]);
        close(path.length(), 1., 1e-14);
        let bbox = path.bounding_box().unwrap();
        for i in 0..=100 {
            let s = 2. * i as f64 / 100.;
            let t = path.offset_parameter(s).unwrap();
            let expected = if s <= 1. {
                s - 0.5 * s * s
            } else {
                0.5 + 0.5 * (s - 1.).powi(2)
            };
            close(t, expected, 2e-15);
            close(path.base_parameter(t).unwrap(), s, 2e-13);
            let p = path.position_at(t).unwrap();
            let q = base.offset_position_at(s, d).unwrap();
            close(p.x, q.x, 2e-14);
            close(p.y, q.y, 2e-14);
            assert!(bbox.contains(p));
        }
        assert_eq!(path.sample(0.5), Err(Error::SingularOffset));
        assert_eq!(path.curvature_at(0.5), Err(Error::SingularOffset));
        let a = path.sample(0.5 - 1e-8).unwrap().tangent();
        let b = path.sample(0.5 + 1e-8).unwrap().tangent();
        assert!(a.x * b.x + a.y * b.y < -0.999999);
    }
}

#[test]
fn cusp_projection_and_intersection() {
    let base = Clothoid::new(Pose::default(), 0., 1., 2.).unwrap();
    let offset = base.offset_with_cusps(1.).unwrap();
    let cusp = offset.position_at(0.5).unwrap();
    let state = base.sample(1.).unwrap();
    let tangent = state.tangent();
    let normal = state.normal();
    // The cusp is a boundary minimum on each branch.
    let query = Point::new(cusp.x + 0.1 * tangent.x, cusp.y + 0.1 * tangent.y);
    for projection in [
        offset.project(query).unwrap(),
        offset.project_with_tolerance(query, 1e-10).unwrap(),
    ] {
        close(projection.s, 0.5, 1e-10);
        close(projection.distance, 0.1, 1e-12);
    }
    let line = Clothoid::segment(
        Pose::new(
            cusp.x - normal.x,
            cusp.y - normal.y,
            state.pose.heading + PI / 2.,
        ),
        2.,
    )
    .unwrap();
    let other = line.offset_with_cusps(0.).unwrap();
    let hits = offset.intersections(&other).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    close(hits[0].s, 0.5, 1e-10);
    close(hits[0].other_s, 1., 1e-10);
    for base_s in [0.25, 1.5] {
        let s = offset.offset_parameter(base_s).unwrap();
        let p = offset.position_at(s).unwrap();
        let hit = offset.project_with_tolerance(p, 1e-10).unwrap();
        close(hit.s, s, 1e-7);
        close(hit.distance, 0., 1e-10);
    }
}

#[test]
fn collapsed_circular_offset_is_a_point() {
    let base = Clothoid::circle_arc(Pose::default(), 0.5, PI).unwrap();
    let offset = base.offset_with_cusps(2.).unwrap();
    assert_eq!(offset.length(), 0.);
    assert_eq!(offset.singular_parameters(), &[0.]);
    assert_eq!(offset.position_at(0.).unwrap(), Point::new(0., 2.));
    assert_eq!(offset.sample(0.), Err(Error::SingularOffset));
    assert_eq!(offset.base_parameter(0.).unwrap(), 0.);
    for s in [0., 1., PI] {
        assert_eq!(offset.offset_parameter(s).unwrap(), 0.);
    }
    let q = offset.project(Point::new(3., 6.)).unwrap();
    assert_eq!(q.s, 0.);
    assert_eq!(q.distance, 5.);
    let line = Clothoid::segment(Pose::new(-1., 2., 0.), 2.)
        .unwrap()
        .offset_with_cusps(0.)
        .unwrap();
    let hits = offset.intersections(&line).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    close(hits[0].s, 0., 1e-14);
    close(hits[0].other_s, 1., 1e-14);
    assert_eq!(offset.intersections(&offset).unwrap().len(), 1);
    let bounds = offset.bounding_box().unwrap();
    assert_eq!(bounds.min(), Point::new(0., 2.));
    assert_eq!(bounds.max(), Point::new(0., 2.));
}

#[test]
fn piecewise_offset_handles_collapsed_segments_and_orientation_flips() {
    // A collapsed circle followed by a straight segment shares the
    // offset center at the join, but the tangent there is undefined.
    let a = Clothoid::circle_arc(Pose::default(), 1., PI / 2.).unwrap();
    let b = Clothoid::segment(a.end().unwrap().pose, 2.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G1).unwrap();
    let path = list.offset_with_cusps(1.).unwrap();
    assert_eq!(path.segment_ends(), &[0., 2.]);
    assert_eq!(path.singular_parameters(), &[0.]);
    assert_eq!(path.base_parameter(0.).unwrap(), 0.);
    close(path.base_parameter(1.).unwrap(), PI / 2. + 1., 1e-14);
    close(path.offset_parameter(PI / 2.).unwrap(), 0., 1e-14);
    assert_eq!(path.sample(0.), Err(Error::SingularOffset));
    // At a G1 curvature jump, the orientation may reverse even though
    // neither arc's endpoint speed is zero.
    let a = Clothoid::segment(Pose::default(), 1.).unwrap();
    let b = Clothoid::circle_arc(a.end().unwrap().pose, 2., 1.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G1).unwrap();
    assert!(list.offset(1.).is_err());
    let path = list.offset_with_cusps(1.).unwrap();
    assert_eq!(path.singular_parameters(), &[1.]);
    assert_eq!(path.sample(1.), Err(Error::SingularOffset));
    assert_eq!(path.position_at(1.).unwrap(), Point::new(1., 1.));
    let a = Clothoid::segment(Pose::default(), 1.).unwrap();
    let b = Clothoid::segment(Pose::new(1., 0., PI / 2.), 1.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G0).unwrap();
    assert_eq!(
        list.offset_with_cusps(0.1),
        Err(Error::DiscontinuousJoin { index: 1 })
    );
    let corner = list.offset_with_cusps(0.).unwrap();
    assert_eq!(corner.singular_parameters(), &[1.]);
    assert_eq!(corner.sample(1.), Err(Error::SingularOffset));
}

#[test]
fn endpoint_cusps_and_reversal() {
    let base = Clothoid::new(Pose::default(), 1., 0.5, 2.).unwrap();
    let offset = base.offset_with_cusps(1.).unwrap();
    assert_eq!(offset.singular_parameters(), &[0.]);
    assert_eq!(offset.sample(0.), Err(Error::SingularOffset));
    assert_eq!(offset.segments().len(), 1);
    let reverse = base.reversed().unwrap().offset_with_cusps(-1.).unwrap();
    close(reverse.length(), offset.length(), 1e-14);
    assert_eq!(reverse.singular_parameters(), &[reverse.length()]);
    for i in 0..=20 {
        let s = offset.length() * i as f64 / 20.;
        let p = offset.position_at(s).unwrap();
        let q = reverse.position_at(reverse.length() - s).unwrap();
        close(p.x, q.x, 1e-13);
        close(p.y, q.y, 1e-13);
    }
}

#[test]
fn cusp_contact_with_a_curved_offset_and_nonisolated_overlap() {
    let a = Clothoid::new(Pose::default(), 0., 1., 2.)
        .unwrap()
        .offset_with_cusps(1.)
        .unwrap();
    let cusp = a.position_at(0.5).unwrap();
    let d = 0.2;
    let b = Clothoid::new(Pose::new(0., 0., 2.07), 0.3, -0.15, 0.8).unwrap();
    let p = b.offset_position_at(0.4, d).unwrap();
    let b = b
        .translated(cusp.x - p.x, cusp.y - p.y)
        .unwrap()
        .offset_with_cusps(d)
        .unwrap();
    let t = b.offset_parameter(0.4).unwrap();
    let hits = a.intersections_with_tolerance(&b, 1e-10).unwrap();
    assert_eq!(hits.len(), 1, "{hits:?}");
    close(hits[0].s, 0.5, 1e-8);
    close(hits[0].other_s, t, 1e-8);
    assert_eq!(a.intersections(&a), Err(Error::NonIsolatedIntersection));
}

#[test]
fn collapsed_offset_contact_with_multiturn_circle() {
    let center = Point::new(0., 2.);
    let point = Clothoid::circle_arc(Pose::default(), 0.5, PI)
        .unwrap()
        .offset_with_cusps(2.)
        .unwrap();
    let circle = Clothoid::circle_arc(Pose::new(center.x, center.y, 0.), 1., 4. * PI)
        .unwrap()
        .offset_with_cusps(0.)
        .unwrap();
    let hits = point.intersections_with_tolerance(&circle, 1e-10).unwrap();
    assert_eq!(hits.len(), 3, "{hits:?}");
    for (i, h) in hits.iter().enumerate() {
        close(h.s, 0., 1e-12);
        close(h.other_s, 2. * PI * i as f64, 1e-9);
    }
}
