use clothoid::{
    AabbTree, BoundingBox, Clothoid, ClothoidSpline, CompositeCurve, Continuity, Error,
    Intersection, Point, Pose, Projection,
};
use std::{f64::consts::PI, ptr};

fn bounds(x: f64, y: f64, w: f64, h: f64) -> BoundingBox {
    BoundingBox::new(Point::new(x, y), Point::new(x + w, y + h)).unwrap()
}

fn close(a: f64, b: f64, eps: f64) {
    assert!((a - b).abs() <= eps, "{a:e} != {b:e} (tol {eps:e})");
}

#[test]
fn empty_and_boundary_queries() {
    let empty = AabbTree::from_boxes(&[]);
    let b = bounds(0., 0., 2., 2.);
    assert!(empty.is_empty());
    assert_eq!(empty.height(), 0);
    assert_eq!(empty.bounding_box(), None);
    assert_eq!(empty.query(&b), vec![]);
    assert_eq!(empty.nearest_box(Point::default()).unwrap(), None);
    assert_eq!(empty.overlapping_pairs(&empty, 0.).unwrap(), vec![]);

    let tree = AabbTree::from_boxes(&[
        bounds(-3., -1., 1., 2.),
        bounds(0., 0., 1., 1.),
        bounds(1., 1., 0., 0.),
        bounds(3., 3., 2., 2.),
        bounds(0., -3., 2., 1.),
    ]);
    assert_eq!(tree.len(), 5);
    assert!(tree.height() > 1);
    assert_eq!(tree.bounding_box(), Some(bounds(-3., -3., 8., 8.)));
    assert_eq!(tree.query(&bounds(1., 1., 0., 0.)), vec![1, 2]);
    assert_eq!(tree.query(&bounds(2., 2., 0., 0.)), vec![]);
    assert_eq!(
        tree.query_with_margin(&bounds(2., 2., 0., 0.), 1.).unwrap(),
        vec![1, 2, 3]
    );
    assert_eq!(tree.nearest_box(Point::new(1., 1.)).unwrap(), Some((1, 0.)));
    assert_eq!(tree.query_with_margin(&b, -1.), Err(Error::InvalidBounds));
    assert_eq!(
        tree.overlapping_pairs(&tree, f64::NAN),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        tree.nearest_box(Point::new(f64::INFINITY, 0.)),
        Err(Error::NonFiniteInput)
    );
}

fn random_boxes(n: usize, seed: u64) -> Vec<BoundingBox> {
    let mut state = seed;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as f64 / 4294967296.0
    };
    (0..n)
        .map(|_| {
            bounds(
                20. * random() - 10.,
                20. * random() - 10.,
                3. * random(),
                3. * random(),
            )
        })
        .collect()
}

#[test]
fn tree_queries_match_brute_force() {
    let left = random_boxes(193, 26);
    let right = random_boxes(147, 71);
    let a = AabbTree::from_boxes(&left);
    let b = AabbTree::from_boxes(&right);
    assert_eq!(a.len(), left.len());
    assert!(a.height() <= 8);

    for query in &right {
        let expected: Vec<_> = left
            .iter()
            .enumerate()
            .filter_map(|(i, box_)| box_.intersects(query).then_some(i))
            .collect();
        assert_eq!(a.query(query), expected);
        let p = query.min();
        let expected = left
            .iter()
            .enumerate()
            .map(|(i, box_)| (i, box_.distance_to_point(p).unwrap()))
            .min_by(|x, y| x.1.total_cmp(&y.1).then_with(|| x.0.cmp(&y.0)));
        assert_eq!(a.nearest_box(p).unwrap(), expected);
    }

    for margin in [0., 0.125, 1.] {
        let mut expected = Vec::new();
        for (i, l) in left.iter().enumerate() {
            let expanded = l.expanded(margin).unwrap();
            for (j, r) in right.iter().enumerate() {
                if expanded.intersects(r) {
                    expected.push((i, j));
                }
            }
        }
        assert_eq!(a.overlapping_pairs(&b, margin).unwrap(), expected);
    }
}

#[test]
fn coincident_boxes_remain_balanced() {
    let b = bounds(2., 3., 0., 0.);
    let tree = AabbTree::from_boxes(&vec![b; 129]);
    assert!(tree.height() <= 8);
    assert_eq!(tree.query(&b), (0..129).collect::<Vec<_>>());
    assert_eq!(tree.nearest_box(Point::new(2., 3.)).unwrap(), Some((0, 0.)));
    let pairs = tree.overlapping_pairs(&tree, 0.).unwrap();
    assert_eq!(pairs.len(), 129 * 129);
    assert_eq!(pairs[0], (0, 0));
    assert_eq!(*pairs.last().unwrap(), (128, 128));
}

fn spline(n: usize) -> CompositeCurve {
    let points: Vec<_> = (0..=n)
        .map(|i| {
            let x = i as f64 * 0.15;
            Point::new(x, 0.8 * (0.35 * x).sin())
        })
        .collect();
    ClothoidSpline::interpolate(&points)
        .unwrap()
        .into_composite()
}

fn brute_projection(curve: &CompositeCurve, p: Point, tolerance: f64) -> Projection {
    let mut best: Option<Projection> = None;
    let mut begin = 0.;
    for (segment, &end) in curve.segments().iter().zip(curve.segment_ends()) {
        let mut q = segment.project_with_tolerance(p, tolerance).unwrap();
        q.s = if q.s == segment.length() {
            end
        } else {
            begin + q.s
        };
        if best.is_none_or(|b| q.distance < b.distance || (q.distance == b.distance && q.s < b.s)) {
            best = Some(q);
        }
        begin = end;
    }
    best.unwrap()
}

#[test]
fn composite_projection_agrees_with_linear_scan() {
    let curve = spline(401);
    let tolerance = 1e-9;
    for i in 0..24 {
        let p = Point::new(2.5 * i as f64 - 1., ((i as f64) * 1.3).cos() * 2.);
        let a = curve.project_with_tolerance(p, tolerance).unwrap();
        let b = brute_projection(&curve, p, tolerance);
        close(a.distance, b.distance, tolerance);
        close(a.s, b.s, 1e-6);
    }
}

#[test]
fn projection_ties_preserve_earliest_parameter() {
    let segments: Vec<_> = (0..16)
        .map(|i| {
            let (x, h) = if i % 2 == 0 { (0., 0.) } else { (2., PI) };
            Clothoid::segment(Pose::new(x, 0., h), 2.).unwrap()
        })
        .collect();
    let curve = CompositeCurve::new(segments, Continuity::G0).unwrap();
    let p = curve.project(Point::new(1., -1.)).unwrap();
    close(p.s, 1., 1e-12);
    close(p.distance, 1., 1e-12);
}

fn brute_intersections(a: &CompositeCurve, b: &CompositeCurve, tol: f64) -> Vec<Intersection> {
    let mut hits = Vec::new();
    let mut sa = 0.;
    for (ca, &ea) in a.segments().iter().zip(a.segment_ends()) {
        let mut sb = 0.;
        for (cb, &eb) in b.segments().iter().zip(b.segment_ends()) {
            for mut h in ca.intersections_with_tolerance(cb, tol).unwrap() {
                h.s = if h.s == ca.length() { ea } else { sa + h.s };
                h.other_s = if h.other_s == cb.length() {
                    eb
                } else {
                    sb + h.other_s
                };
                hits.push(h);
            }
            sb = eb;
        }
        sa = ea;
    }
    hits.sort_by(|l, r| {
        l.s.total_cmp(&r.s)
            .then_with(|| l.other_s.total_cmp(&r.other_s))
    });
    hits.dedup_by(|l, r| {
        (l.s - r.s).abs() <= 8. * tol && (l.other_s - r.other_s).abs() <= 8. * tol
    });
    hits
}

#[test]
fn dual_tree_intersections_agree_with_brute_force() {
    let a = spline(137);
    let points: Vec<_> = (0..=119)
        .map(|i| {
            let x = i as f64 * 0.17 + 0.031;
            Point::new(x, 0.25 * (0.22 * x + 0.4).cos())
        })
        .collect();
    let b = ClothoidSpline::interpolate(&points)
        .unwrap()
        .into_composite();
    let tol = 1e-9;
    let actual = a.intersections_with_tolerance(&b, tol).unwrap();
    let expected = brute_intersections(&a, &b, tol);
    assert!(!actual.is_empty());
    assert_eq!(actual.len(), expected.len());
    for (l, r) in actual.iter().zip(expected) {
        close(l.s, r.s, 1e-8);
        close(l.other_s, r.other_s, 1e-8);
        assert!(l.residual <= tol);
    }
}

#[test]
fn cache_is_shared_threadsafe_and_not_part_of_equality() {
    let a = spline(128);
    let before = a.clone();
    assert_eq!(a, before);
    let tree = a.spatial_index().unwrap();
    assert_eq!(tree.len(), a.segments().len());
    assert!(ptr::eq(tree, a.spatial_index().unwrap()));
    assert!(ptr::eq(tree, before.spatial_index().unwrap()));
    assert_eq!(a, before);
    let b = a.translated(3., -4.).unwrap();
    let bbox = b.bounding_box().unwrap();
    let base = a.bounding_box().unwrap();
    close(bbox.min().x, base.min().x + 3., 1e-10);
    close(bbox.max().y, base.max().y - 4., 1e-10);
    assert!(!ptr::eq(tree, b.spatial_index().unwrap()));
    // Starting from an uncached curve, concurrent queries must see
    // the same successfully initialized tree.
    let fresh = spline(256);
    std::thread::scope(|scope| {
        let jobs: Vec<_> = (0..4)
            .map(|i| {
                let curve = &fresh;
                scope.spawn(move || {
                    let tree_address = curve.spatial_index().unwrap() as *const AabbTree as usize;
                    let projection = curve.project(Point::new(i as f64 * 2., 1.)).unwrap();
                    assert!(projection.distance.is_finite());
                    tree_address
                })
            })
            .collect();
        let addresses: Vec<_> = jobs.into_iter().map(|j| j.join().unwrap()).collect();
        assert!(addresses.iter().all(|a| *a == addresses[0]));
    });
}
