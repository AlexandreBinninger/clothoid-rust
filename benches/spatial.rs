//! Compare cached AABB-tree queries with a cached linear broad phase.
//! Run: cargo bench --bench spatial

use clothoid::{
    BoundingBox, Clothoid, ClothoidSpline, CompositeCurve, Continuity, Point, Pose, Projection,
};
use std::{hint::black_box, time::Instant};

fn median_ns(mut f: impl FnMut(), iterations: u32) -> f64 {
    for _ in 0..2 {
        f();
    }
    let mut samples = [0.0; 5];
    for sample in &mut samples {
        let start = Instant::now();
        for _ in 0..iterations {
            f();
        }
        *sample = start.elapsed().as_secs_f64() * 1e9 / f64::from(iterations);
    }
    samples.sort_by(f64::total_cmp);
    samples[2]
}

fn smooth_spline(n: usize) -> CompositeCurve {
    let points: Vec<_> = (0..=n)
        .map(|i| {
            let x = i as f64 * 0.15;
            Point::new(x, 2.0 * (x * 0.05).sin())
        })
        .collect();
    ClothoidSpline::interpolate(&points)
        .unwrap()
        .into_composite()
}

fn transverse_list(n: usize) -> CompositeCurve {
    let x = (n as f64 * 0.15) * 0.731 + 0.023;
    let segments = (0..n).map(|i| {
        Clothoid::segment(
            Pose::new(
                x,
                (i as f64 - n as f64 / 2.0) * 0.15,
                std::f64::consts::FRAC_PI_2,
            ),
            0.15,
        )
        .unwrap()
    });
    CompositeCurve::new(segments, Continuity::G2).unwrap()
}

fn cached_boxes(c: &CompositeCurve) -> Vec<BoundingBox> {
    c.segments()
        .iter()
        .map(|s| s.bounding_box().unwrap())
        .collect()
}

fn linear_projection(
    curve: &CompositeCurve,
    boxes: &[BoundingBox],
    p: Point,
    tol: f64,
) -> Projection {
    let mut best: Option<Projection> = None;
    let mut begin = 0.;
    for ((segment, &end), box_) in curve.segments().iter().zip(curve.segment_ends()).zip(boxes) {
        let lower = box_.distance_to_point(p).unwrap();
        if best.is_none_or(|candidate| lower <= candidate.distance) {
            let mut candidate = segment.project_with_tolerance(p, tol).unwrap();
            candidate.s = if candidate.s == segment.length() {
                end
            } else {
                begin + candidate.s
            };
            if best.is_none_or(|b| {
                candidate.distance < b.distance
                    || (candidate.distance == b.distance && candidate.s < b.s)
            }) {
                best = Some(candidate);
            }
        }
        begin = end;
    }
    best.unwrap()
}

fn linear_intersections(
    a: &CompositeCurve,
    b: &CompositeCurve,
    ab: &[BoundingBox],
    bb: &[BoundingBox],
    tol: f64,
) -> usize {
    let mut hits = 0;
    for (ca, abox) in a.segments().iter().zip(ab) {
        let box_ = abox.expanded(tol).unwrap();
        for (cb, bbox) in b.segments().iter().zip(bb) {
            if box_.intersects(bbox) {
                hits += ca.intersections_with_tolerance(cb, tol).unwrap().len();
            }
        }
    }
    hits
}

fn main() {
    if cfg!(debug_assertions) {
        return;
    }
    let tol = 1e-9;
    for n in [1024, 4096] {
        let a = smooth_spline(n);
        let b = transverse_list(n);
        assert_eq!(a.segments().len(), n);
        assert_eq!(b.segments().len(), n);
        let ab = cached_boxes(&a);
        let bb = cached_boxes(&b);
        // Both baselines reuse their segment boxes. The first-index timing
        // includes the actual box computations and median-split build.
        let t = Instant::now();
        let index = a.spatial_index().unwrap();
        let first_index_ns = t.elapsed().as_secs_f64() * 1e9;
        b.spatial_index().unwrap();
        let candidates = index
            .overlapping_pairs(b.spatial_index().unwrap(), tol)
            .unwrap()
            .len();
        let p = Point::new(n as f64 * 0.15 * 0.73, 1.4);
        let fast = a.project_with_tolerance(p, tol).unwrap();
        let slow = linear_projection(&a, &ab, p, tol);
        assert!((fast.distance - slow.distance).abs() < tol);
        let actual = a.intersections_with_tolerance(&b, tol).unwrap().len();
        let expected = linear_intersections(&a, &b, &ab, &bb, tol);
        assert_eq!(actual, expected);
        assert_eq!(actual, 1);
        let fast_projection = median_ns(
            || {
                black_box(
                    black_box(&a)
                        .project_with_tolerance(black_box(p), tol)
                        .unwrap(),
                );
            },
            1000,
        );
        let slow_projection = median_ns(
            || {
                black_box(linear_projection(black_box(&a), &ab, black_box(p), tol));
            },
            20,
        );
        let fast_pairs = median_ns(
            || {
                black_box(
                    black_box(&a)
                        .intersections_with_tolerance(black_box(&b), tol)
                        .unwrap(),
                );
            },
            200,
        );
        let slow_pairs = median_ns(
            || {
                black_box(linear_intersections(
                    black_box(&a),
                    black_box(&b),
                    &ab,
                    &bb,
                    tol,
                ));
            },
            1,
        );
        println!(
            "{n} segments ({} nodes, {} levels), first index {:.3} ms",
            index.node_count(),
            index.height(),
            first_index_ns / 1e6
        );
        println!(
            "  broad phase retained {candidates} of {} possible segment pairs",
            n * n
        );
        println!(
            "  projection    linear {:10.1} ns | tree {:10.1} ns | {:8.1}x",
            slow_projection,
            fast_projection,
            slow_projection / fast_projection
        );
        println!(
            "  intersections linear {:10.1} ns | tree {:10.1} ns | {:8.1}x",
            slow_pairs,
            fast_pairs,
            slow_pairs / fast_pairs
        );
    }
}
