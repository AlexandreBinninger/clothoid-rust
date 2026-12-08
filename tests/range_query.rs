use clothoid::{Clothoid, CompositeCurve, Continuity, Error, Point, Pose};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} != {b}");
}

fn line() -> CompositeCurve {
    CompositeCurve::new(
        (0..4).map(|i| Clothoid::segment(Pose::new(i as f64, 0., 0.), 1.).unwrap()),
        Continuity::G2,
    )
    .unwrap()
}

#[test]
fn ranges_preserve_global_parameters_and_clip_boundary_segments() {
    let c = line();
    let p = c.project_in_range(Point::new(3.9, 0.5), 0.3, 2.2).unwrap();
    close(p.projection.s, 2.2);
    close(p.projection.point.x, 2.2);
    assert_eq!(p.segment_index, 2);
    let p = c.project_in_range(Point::new(-1., 0.5), 1.3, 3.8).unwrap();
    close(p.projection.s, 1.3);
    assert_eq!(p.segment_index, 1);
    let p = c.project_in_range(Point::new(0., 0.), 1.4, 1.4).unwrap();
    close(p.projection.s, 1.4);
    let p = c.project_in_segments(Point::new(0., 0.), 1, 2).unwrap();
    close(p.projection.s, 1.);
    assert_eq!(p.segment_index, 1);
    assert_eq!(
        c.project_in_range(Point::new(0., 0.), 3., 1.),
        Err(Error::ParameterOutOfRange)
    );
    assert_eq!(
        c.project_in_segments(Point::new(0., 0.), 0, 4),
        Err(Error::ParameterOutOfRange)
    );
    assert_eq!(
        c.project_in_range(Point::new(0., 0.), f64::NAN, 1.),
        Err(Error::NonFiniteInput)
    );
}

#[test]
fn closed_ranges_wrap_without_changing_strict_sampling() {
    let pts = [
        Point::new(0., 0.),
        Point::new(2., 0.),
        Point::new(2., 2.),
        Point::new(0., 2.),
        Point::new(0., 0.),
    ];
    let c = CompositeCurve::new(
        pts.windows(2)
            .map(|p| Clothoid::segment_between(p[0], p[1]).unwrap()),
        Continuity::G0,
    )
    .unwrap();
    assert_eq!(c.sample(-0.5), Err(Error::ParameterOutOfRange));
    close(c.sample_wrapped(-0.5).unwrap().pose.position.y, 0.5);
    close(c.sample_wrapped(8.5).unwrap().pose.position.x, 0.5);
    let p = c.project_in_range(Point::new(0., 1.5), 7., 0.5).unwrap();
    close(p.projection.s, 7.);
    let p = c.project_in_segments(Point::new(1.5, 0.1), 3, 0).unwrap();
    close(p.projection.s, 1.5);
    let part = c.trimmed_closed(7., 0.5).unwrap();
    close(part.length(), 1.5);
    close(part.start().pose.position.y, 1.);
    close(part.end().unwrap().pose.position.x, 0.5);
    assert_eq!(c.trimmed_closed(1., 1.), Err(Error::EmptyCurve));
}

#[test]
fn find_st_distinguishes_normal_coordinates_from_endpoint_minima() {
    let c = line();
    let p = c.find_st(Point::new(2.5, 1.2)).unwrap().unwrap();
    assert_eq!(p.segment_index, 2);
    close(p.projection.s, 2.5);
    close(p.projection.lateral, 1.2);
    assert_eq!(c.find_st(Point::new(4.1, 1.2)).unwrap(), None);
    assert_eq!(
        c.find_st_in_segments(Point::new(2.5, 1.2), 0, 1).unwrap(),
        None
    );
}

#[test]
fn collisions_include_overlaps_and_offsets() {
    let a = Clothoid::segment(Pose::new(0., 0., 0.), 4.).unwrap();
    let b = a.trimmed(1., 3.).unwrap();
    assert_eq!(a.intersections(&b), Err(Error::NonIsolatedIntersection));
    assert!(a.collides(&b).unwrap());
    assert!(!a.collides(&b.translated(0., 1.).unwrap()).unwrap());
    let c = Clothoid::segment_between(Point::new(2., -1.), Point::new(2., 1.)).unwrap();
    assert!(a.collides(&c).unwrap());
    let list = line();
    assert!(list.collides(&list).unwrap());
    assert!(!list.collides(&list.translated(0., 1.).unwrap()).unwrap());
    assert!(
        a.offset(0.5)
            .unwrap()
            .collides(&c.offset(0.).unwrap())
            .unwrap()
    );
    assert!(
        list.offset(1.)
            .unwrap()
            .collides(&list.translated(0., 1.).unwrap().offset(0.).unwrap())
            .unwrap()
    );
    assert_eq!(
        a.collides_with_tolerance(&b, 0.),
        Err(Error::InvalidTolerance)
    );
}
