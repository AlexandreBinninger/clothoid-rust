use clothoid::{Clothoid, CompositeCurve, Continuity, Error, Point, PolyLine, Pose};

fn close(a: f64, b: f64, t: f64) {
    assert!((a - b).abs() <= t, "{a:e} != {b:e}");
}

#[test]
fn append_preserves_continuity_and_detaches_cached_index() {
    let first = Clothoid::segment(Pose::default(), 2.).unwrap();
    let mut list = CompositeCurve::new([first], Continuity::G2).unwrap();
    let original = list.clone();
    assert_eq!(list.spatial_index().unwrap().len(), 1);
    assert_eq!(
        list.push_segment(Clothoid::segment(Pose::new(4., 0., 0.), 1.).unwrap()),
        Err(Error::DiscontinuousJoin { index: 1 })
    );
    assert_eq!(list, original);
    list.push_clothoid(0., 0.2, 1.).unwrap();
    assert_eq!(list.spatial_index().unwrap().len(), 2);
    assert_eq!(original.spatial_index().unwrap().len(), 1);
    assert_eq!(original.length(), 2.);
    assert_eq!(list.length(), 3.);
    assert_eq!(
        list.push_clothoid(0., 0., 1.),
        Err(Error::DiscontinuousJoin { index: 2 })
    );
    let mut g1 = CompositeCurve::new([first], Continuity::G1).unwrap();
    g1.push_g1(Pose::new(4., 1., 0.3)).unwrap();
    close(g1.end().unwrap().pose.position.x, 4., 1e-12);
    close(g1.end().unwrap().pose.position.y, 1., 1e-12);
}

#[test]
fn profiles_and_nodes_and_text_tables() {
    let list = CompositeCurve::from_curvature_profile(
        Pose::new(2., -1., 0.3),
        &[3., 4., 5., 8.],
        &[-0.2, 0.1, 0.1, 0.3],
    )
    .unwrap();
    let nodes = list.nodes().unwrap();
    for ((s, state), (expected_s, k)) in
        nodes
            .iter()
            .zip([(0., -0.2), (1., 0.1), (2., 0.1), (5., 0.3)])
    {
        close(*s, expected_s, 1e-12);
        close(state.curvature, k, 1e-12);
    }
    let table = list.export_table();
    assert_eq!(
        CompositeCurve::from_table(&table, Continuity::G2).unwrap(),
        list
    );
    let endpoints = list.save_endpoints().unwrap();
    let loaded = CompositeCurve::from_endpoint_table(&endpoints, Continuity::G2, 1e-9).unwrap();
    for (a, b) in loaded.segments().iter().zip(list.segments()) {
        close(a.length(), b.length(), 1e-10);
        close(a.initial_curvature(), b.initial_curvature(), 1e-10);
        close(a.curvature_rate(), b.curvature_rate(), 1e-10);
    }
    assert_eq!(
        CompositeCurve::from_table("1 2 3 4 5", Continuity::G0),
        Err(Error::InvalidCurveTable)
    );
    assert_eq!(
        CompositeCurve::from_table("0 0 0 0 NaN 1", Continuity::G0),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        CompositeCurve::from_endpoint_table("# comment\n0 0 0 0", Continuity::G0, 1e-8),
        Err(Error::InvalidCurveTable)
    );
    assert_eq!(
        CompositeCurve::from_endpoint_table("0 0 0 1\n1 0 0 1", Continuity::G0, 1e-8),
        Err(Error::NoConvergence)
    );
    assert_eq!(
        CompositeCurve::from_curvature_profile(Pose::default(), &[0., 1., 1.], &[0., 0., 0.]),
        Err(Error::InvalidProfile)
    );
    assert_eq!(
        CompositeCurve::from_curvature_profile(Pose::default(), &[0., 1.], &[0.]),
        Err(Error::InvalidProfile)
    );
}

#[test]
fn exact_table_supports_winding_and_nodes_use_right_side() {
    let circle =
        Clothoid::circle_arc(Pose::new(0., 0., 0.), 1., 2. * std::f64::consts::TAU).unwrap();
    let c = CompositeCurve::new([circle], Continuity::G2).unwrap();
    assert_eq!(
        CompositeCurve::from_table(&c.export_table(), Continuity::G2).unwrap(),
        c
    );
    let p = PolyLine::from_points(&[Point::new(0., 0.), Point::new(1., 0.), Point::new(1., 1.)])
        .unwrap();
    let nodes = p.as_composite().nodes().unwrap();
    close(nodes[1].1.pose.heading, std::f64::consts::FRAC_PI_2, 1e-12);
    close(p.sample(1.).unwrap().pose.heading, 0., 1e-12);
}

#[test]
fn polyline_append_is_transactional() {
    let mut p = PolyLine::from_points(&[Point::new(0., 0.), Point::new(1., 0.)]).unwrap();
    assert_eq!(
        p.push_point(Point::new(1., 0.)),
        Err(Error::CoincidentEndpoints)
    );
    assert_eq!(p.vertices().len(), 2);
    p.push_point(Point::new(1., 2.)).unwrap();
    assert_eq!(p.length(), 3.);
    assert_eq!(p.vertices().len(), 3);
    assert_eq!(p.as_composite().spatial_index().unwrap().len(), 2);
}

#[test]
fn adaptive_samples_bound_arc_length_and_heading() {
    let c = Clothoid::new(Pose::default(), -0.4, 0.4, 5.).unwrap();
    for distance in [0., 1., -1.] {
        let samples = c.offset_adaptive_parameters(distance, 0.3, 0.13).unwrap();
        assert_eq!(samples[0], 0.);
        assert_eq!(*samples.last().unwrap(), c.length());
        assert!(samples.contains(&1.)); // inflection
        if distance == 1. {
            assert!(samples.iter().any(|s| (s - 3.5).abs() < 1e-14));
        }
        for pair in samples.windows(2) {
            assert!(pair[1] > pair[0]);
            let arc = c.trimmed(pair[0], pair[1]).unwrap();
            let heading = arc.heading_total_variation().unwrap();
            assert!(heading <= 0.13 + 1e-14);
            let length = arc.offset_with_cusps(distance).unwrap().length();
            assert!(length <= 0.3 + 1e-14);
        }
    }
    let (a, b) = c.split_at(2.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();
    assert!(list.adaptive_parameters(0.5, 0.2).unwrap().contains(&2.));
    assert_eq!(c.adaptive_parameters(0., 0.2), Err(Error::InvalidTolerance));
    assert_eq!(
        Clothoid::segment(Pose::default(), 0.)
            .unwrap()
            .adaptive_parameters(1., 1.)
            .unwrap(),
        vec![0.]
    );
}
