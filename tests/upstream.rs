//! Frozen outputs from the pinned upstream C++ library. The independently
//! generated high-precision fixture adjudicates numerical discrepancies.
use clothoid::{
    Clothoid, CurveSample, Pose, fit_g2,
    fresnel::{generalized, generalized_moments},
};
use std::f64::consts::PI;

fn f(fields: &[&str], index: usize) -> f64 {
    fields[index].parse().unwrap()
}

fn heading_error(a: f64, b: f64) -> f64 {
    let (s, c) = (a - b).sin_cos();
    s.atan2(c).abs()
}

#[test]
fn upstream_fresnel_comparison() {
    let upstream = include_str!("data/upstream_fresnel.csv").lines().skip(1);
    let reference = include_str!("data/fresnel.csv").lines().skip(1);
    let mut count = 0;
    let mut failed = 0;
    let mut rust_worst: f64 = 0.0;
    let mut upstream_worst: f64 = 0.0;
    let mut upstream_scalar_worst: f64 = 0.0;
    let mut ordinary_rust_worst: f64 = 0.0;
    let mut ordinary_cpp_worst: f64 = 0.0;
    let mut ordinary_cpp_scalar: f64 = 0.0;
    for (up, reference) in upstream.zip(reference) {
        let u: Vec<_> = up.split(',').collect();
        let r: Vec<_> = reference.split(',').collect();
        let (a, b, c) = (f(&u, 0), f(&u, 1), f(&u, 2));
        assert_eq!([a, b, c], [f(&r, 0), f(&r, 1), f(&r, 2)]);
        let rust = generalized_moments(a, b, c).unwrap();
        let scalar = generalized(a, b, c).unwrap();
        let ordinary = a.abs() <= 100.0 && b.abs() <= 100.0;
        let mut err: f64 = 0.0;
        for (k, value) in rust.iter().enumerate() {
            err = err.max((value.cos - f(&r, 3 + 2 * k)).hypot(value.sin - f(&r, 4 + 2 * k)));
        }
        err = err.max((scalar.cos - f(&r, 3)).hypot(scalar.sin - f(&r, 4)));
        rust_worst = rust_worst.max(err);
        assert!(err <= 2e-14);
        if ordinary {
            ordinary_rust_worst = ordinary_rust_worst.max(err);
        }
        // Do not treat inaccurate or non-finite upstream values as ground
        // truth. The independent reference is authoritative for this test.
        if u[3] != "ok" {
            failed += 1;
            assert!(!ordinary, "unexpected upstream failure in ordinary domain");
        } else {
            for (k, value) in rust.iter().enumerate() {
                let err = (f(&u, 4 + 2 * k) - f(&r, 3 + 2 * k))
                    .hypot(f(&u, 5 + 2 * k) - f(&r, 4 + 2 * k));
                upstream_worst = upstream_worst.max(err);
                if ordinary {
                    ordinary_cpp_worst = ordinary_cpp_worst.max(err);
                    // This is a compatibility check, not our accuracy target.
                    assert!(err < 3e-10);
                    let difference =
                        (value.cos - f(&u, 4 + 2 * k)).hypot(value.sin - f(&u, 5 + 2 * k));
                    assert!(difference < 3e-10);
                }
            }
            let err = (f(&u, 10) - f(&r, 3)).hypot(f(&u, 11) - f(&r, 4));
            upstream_scalar_worst = upstream_scalar_worst.max(err);
            if ordinary {
                ordinary_cpp_scalar = ordinary_cpp_scalar.max(err);
                assert!(err < 1e-12);
            }
        }
        count += 1;
    }
    assert_eq!(count, 418);
    println!(
        "Fresnel: {count} cases, upstream non-finite/error {failed}; worst errors Rust {rust_worst:e}, C++ moments {upstream_worst:e}, C++ scalar {upstream_scalar_worst:e}"
    );
    println!(
        "Ordinary domain: Rust {ordinary_rust_worst:e}, C++ moments {ordinary_cpp_worst:e}, C++ scalar {ordinary_cpp_scalar:e}"
    );
}

#[test]
fn upstream_g1_comparison() {
    let mut same_branch = 0;
    let mut branch_cases = 0;
    let mut cpp_endpoint_failures = 0;
    let mut max_length_difference: f64 = 0.0;
    let mut max_endpoint_error: f64 = 0.0;
    for line in include_str!("data/upstream_g1.csv").lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        let start = Pose::new(f(&fields, 0), f(&fields, 1), f(&fields, 2));
        let end = Pose::new(f(&fields, 3), f(&fields, 4), f(&fields, 5));
        let dx = end.position.x - start.position.x;
        let dy = end.position.y - start.position.y;
        let chord = dx.hypot(dy);
        let direction = dy.atan2(dx);
        let phi0 = (start.heading - direction)
            .sin()
            .atan2((start.heading - direction).cos());
        let phi1 = (end.heading - direction)
            .sin()
            .atan2((end.heading - direction).cos());
        let curve =
            Clothoid::fit_g1(start, end).unwrap_or_else(|e| panic!("{start:?} -> {end:?}: {e:?}"));
        let actual = curve.end().unwrap();
        let err = (actual.pose.position.x - end.position.x)
            .hypot(actual.pose.position.y - end.position.y)
            / chord;
        max_endpoint_error = max_endpoint_error.max(err);
        assert!(err < 1e-10 && heading_error(actual.pose.heading, end.heading) < 1e-10);

        if fields[6] == "ok" {
            let cpp_error =
                (f(&fields, 10) - end.position.x).hypot(f(&fields, 11) - end.position.y) / chord;
            if cpp_error > 1e-9 || heading_error(f(&fields, 12), end.heading) > 1e-9 {
                cpp_endpoint_failures += 1;
            }
        }

        // Exact π ties and straddling backward angles intentionally use
        // different branch selection in Rust. Check endpoints, not shape.
        let seam = (phi0.abs() - PI).abs() < 1e-12
            || (phi1.abs() - PI).abs() < 1e-12
            || (phi0.abs() > 0.75 * PI && phi1.abs() > 0.75 * PI && phi0.signum() != phi1.signum());
        if seam {
            branch_cases += 1;
            continue;
        }
        assert_eq!(fields[6], "ok");
        let length_error = (curve.length() - f(&fields, 7)).abs() / chord;
        max_length_difference = max_length_difference.max(length_error);
        assert!(length_error < 1e-9, "length disparity at {phi0} {phi1}");
        assert!((curve.initial_curvature() - f(&fields, 8)).abs() * chord < 1e-8);
        assert!((curve.curvature_rate() - f(&fields, 9)).abs() * chord * chord < 1e-8);
        same_branch += 1;
    }
    assert_eq!(same_branch + branch_cases, 293);
    println!(
        "G1: {same_branch} same-branch parameter comparisons, {branch_cases} seam cases; max normalized length difference {max_length_difference:e}, Rust endpoint error {max_endpoint_error:e}; C++ endpoint failures {cpp_endpoint_failures}"
    );
}

#[test]
fn upstream_g2_comparison() {
    let mut count = 0;
    let mut max_error: f64 = 0.0;
    let mut max_length_error: f64 = 0.0;
    let mut max_segment_error: f64 = 0.0;
    let mut max_curvature_error: f64 = 0.0;
    let mut cpp_join_error: f64 = 0.0;
    for line in include_str!("data/upstream_g2.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        let start = CurveSample {
            pose: Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            curvature: f(&v, 3),
        };
        let end = CurveSample {
            pose: Pose::new(f(&v, 4), f(&v, 5), f(&v, 6)),
            curvature: f(&v, 7),
        };
        assert_eq!(v[8], "ok");
        let path = clothoid::fit_g2_with_angle_limits(start, end, 0., 0.)
            .unwrap_or_else(|e| panic!("{start:?} -> {end:?}: {e:?}"));
        assert_eq!(fit_g2(start, end).unwrap(), path);
        let sample = path.end().unwrap();
        let chord = (end.pose.position.x - start.pose.position.x)
            .hypot(end.pose.position.y - start.pose.position.y);
        let cpp_end_error =
            (f(&v, 10) - end.pose.position.x).hypot(f(&v, 11) - end.pose.position.y) / chord;
        assert!(cpp_end_error < 1e-9);
        assert!(heading_error(f(&v, 12), end.pose.heading) < 1e-9);
        assert!((f(&v, 13) - end.curvature).abs() * chord < 1e-9);
        let join_error = (f(&v, 14) / chord).max(f(&v, 15)).max(f(&v, 16) * chord);
        cpp_join_error = cpp_join_error.max(join_error);
        assert!(join_error < 1e-7);
        let err = (sample.pose.position.x - end.pose.position.x)
            .hypot(sample.pose.position.y - end.pose.position.y)
            / chord;
        max_error = max_error.max(err);
        let [length_error, segment_error, curvature_error] =
            compare_three_arc_shape(&path, &v, 8, chord);
        max_length_error = max_length_error.max(length_error);
        max_segment_error = max_segment_error.max(segment_error);
        max_curvature_error = max_curvature_error.max(curvature_error);
        assert!(err < 1e-10);
        assert!(heading_error(sample.pose.heading, end.pose.heading) < 1e-10);
        assert!((sample.curvature - end.curvature).abs() * chord < 1e-10);
        assert!(path.length() >= chord * (1.0 - 1e-12));
        for pair in path.segments().windows(2) {
            let left = pair[0].end().unwrap();
            assert_eq!(left.pose, pair[1].start());
            assert_eq!(left.curvature, pair[1].initial_curvature());
        }
        count += 1;
    }
    assert_eq!(count, 82);
    println!(
        "G2: {count} upstream fits matched, max normalized endpoint error {max_error:e}, total length difference {max_length_error:e}, segment length difference {max_segment_error:e}, join curvature difference {max_curvature_error:e}; C++ max normalized join error {cpp_join_error:e}"
    );
}

// The status field is followed by upstream total length, final state,
// join residuals, segment lengths, and the two join curvatures.
fn compare_three_arc_shape(
    path: &clothoid::G2Curve,
    v: &[&str],
    status: usize,
    chord: f64,
) -> [f64; 3] {
    let length_error = (path.length() - f(v, status + 1)).abs() / chord;
    let segment_error = path
        .segments()
        .iter()
        .enumerate()
        .map(|(i, c)| (c.length() - f(v, status + 9 + i)).abs() / chord)
        .fold(0.0_f64, f64::max);
    let curvature_error = path.segments()[1..]
        .iter()
        .enumerate()
        .map(|(i, c)| (c.initial_curvature() - f(v, status + 12 + i)).abs() * chord)
        .fold(0.0_f64, f64::max);
    assert!(
        length_error < 1e-8 && segment_error < 1e-8 && curvature_error < 1e-7,
        "Three-arc shape mismatch {v:?}: {length_error:e} {segment_error:e} {curvature_error:e}"
    );
    [length_error, segment_error, curvature_error]
}

#[test]
fn upstream_g2_fixed_lengths_and_angle_controls() {
    use clothoid::{fit_g2_fixed_lengths, fit_g2_with_angle_limits};
    for (name, data, fixed, expected_count) in [
        (
            "fixed lengths",
            include_str!("data/upstream_g2_fixed_lengths.csv"),
            true,
            29,
        ),
        (
            "angle controls",
            include_str!("data/upstream_g2_angle_limits.csv"),
            false,
            21,
        ),
    ] {
        let mut count = 0;
        let mut matching = 0;
        let mut upstream_failed = 0;
        let mut additional = 0;
        let mut worst = [0.0_f64; 3];
        let mut max_endpoint = 0.0_f64;
        for line in data.lines().skip(1) {
            let v: Vec<_> = line.split(',').collect();
            count += 1;
            let start = CurveSample {
                pose: Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
                curvature: f(&v, 3),
            };
            let end = CurveSample {
                pose: Pose::new(f(&v, 4), f(&v, 5), f(&v, 6)),
                curvature: f(&v, 7),
            };
            let chord = (end.pose.position.x - start.pose.position.x)
                .hypot(end.pose.position.y - start.pose.position.y);
            let (a, b) = (f(&v, 8), f(&v, 9));
            let result = if fixed {
                fit_g2_fixed_lengths(start, end, a, b)
            } else {
                fit_g2_with_angle_limits(start, end, a, b)
            };
            if v[10] != "ok" {
                upstream_failed += 1;
                if result.is_err() {
                    continue;
                }
                additional += 1;
                println!("{name}: additional valid Rust result {line}");
            }
            let path = result.unwrap_or_else(|e| panic!("{name}: {line}: {e:?}"));
            assert_eq!(path.start(), start);
            assert!(path.segments().iter().all(|c| c.length() > 0.));
            if fixed {
                assert_eq!(path.segments()[0].length(), a);
                assert_eq!(path.segments()[2].length(), b);
            }
            let actual = path.end().unwrap();
            let err = (actual.pose.position.x - end.pose.position.x)
                .hypot(actual.pose.position.y - end.pose.position.y)
                / chord;
            max_endpoint = max_endpoint.max(err);
            assert!(err < 1e-10);
            assert!(heading_error(actual.pose.heading, end.pose.heading) < 1e-10);
            assert!((actual.curvature - end.curvature).abs() * chord < 1e-10);
            for pair in path.segments().windows(2) {
                let join = pair[0].end().unwrap();
                assert_eq!(join.pose, pair[1].start());
                assert_eq!(join.curvature, pair[1].initial_curvature());
            }
            if v[10] == "ok" {
                matching += 1;
                for (max, error) in worst
                    .iter_mut()
                    .zip(compare_three_arc_shape(&path, &v, 10, chord))
                {
                    *max = max.max(error);
                }
            }
        }
        assert_eq!(count, expected_count);
        assert_eq!(matching + upstream_failed, count);
        println!(
            "G2 {name}: {matching}/{count} upstream fits matched, {upstream_failed} upstream failures, {additional} additional Rust solutions; max normalized total length, segment length, join curvature differences {:e}, {:e}, {:e}; max endpoint {max_endpoint:e}",
            worst[0], worst[1], worst[2]
        );
    }
}

#[test]
fn upstream_spline_comparison() {
    use clothoid::{ClothoidSpline, Continuity, Point, SplineMethod};
    let mut count = 0;
    let mut worst_length: f64 = 0.0;
    let mut worst_heading: f64 = 0.0;
    for line in include_str!("data/upstream_spline.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[4], "ok");
        let mut points: Vec<Point> = v[3]
            .split(';')
            .map(|pair| {
                let (x, y) = pair.split_once(':').unwrap();
                Point::new(x.parse().unwrap(), y.parse().unwrap())
            })
            .collect();
        let spline = if v[0] == "periodic" {
            let spline = ClothoidSpline::interpolate_periodic(&points).unwrap();
            assert!(spline.as_composite().is_closed(Continuity::G2).unwrap());
            points.push(points[0]);
            spline
        } else {
            ClothoidSpline::interpolate_clamped(&points, f(&v, 1), f(&v, 2)).unwrap()
        };
        assert_eq!(spline.method(), SplineMethod::SingleClothoid);
        assert_eq!(spline.segments().len(), points.len() - 1);
        let cpp_length = f(&v, 5);
        let length_error = (spline.length() - cpp_length).abs() / cpp_length;
        worst_length = worst_length.max(length_error);
        assert!(length_error < 1e-9);
        let headings: Vec<f64> = v[6].split(';').map(|x| x.parse().unwrap()).collect();
        assert_eq!(headings.len(), points.len());
        for (i, &s) in spline.waypoint_parameters().iter().enumerate() {
            let sample = spline.sample(s).unwrap();
            let position_error =
                (sample.pose.position.x - points[i].x).hypot(sample.pose.position.y - points[i].y);
            assert!(position_error / cpp_length < 1e-10);
            let heading_error = heading_error(sample.pose.heading, headings[i]);
            worst_heading = worst_heading.max(heading_error);
            assert!(
                heading_error < 1e-8,
                "case {count}, waypoint {i}, error {heading_error:e}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 12);
    println!(
        "Spline P1/P2: {count} cases; max relative length difference {worst_length:e}, heading difference {worst_heading:e}"
    );
}

#[test]
fn upstream_geometry_comparison() {
    use clothoid::Point;
    let mut count = 0;
    let (mut max_distance, mut max_offset, mut max_box_gap) = (0.0_f64, 0.0_f64, 0.0_f64);
    for line in include_str!("data/upstream_geometry.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        let curve = Clothoid::new(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            f(&v, 3),
            f(&v, 4),
            f(&v, 5),
        )
        .unwrap();
        assert_eq!(v[10], "ok");
        let b = curve.bounding_box().unwrap();
        // Upstream's geometric boxes are conservative, not claimed tight.
        let gaps = [
            b.min().x - f(&v, 11),
            b.min().y - f(&v, 12),
            f(&v, 13) - b.max().x,
            f(&v, 14) - b.max().y,
        ];
        for gap in gaps {
            assert!(gap >= -1e-9 * curve.length(), "bounding box mismatch {b:?}");
            max_box_gap = max_box_gap.max(gap);
        }
        let query = Point::new(f(&v, 6), f(&v, 7));
        let p = curve.project(query).unwrap();
        let verified = curve
            .project_with_tolerance(query, 1e-11 * curve.length())
            .unwrap();
        assert!(
            (p.distance - verified.distance).abs() < 1e-9 * curve.length(),
            "specialized/verified projection mismatch: {p:?} vs {verified:?}"
        );
        let d = (p.distance - f(&v, 18)).abs();
        max_distance = max_distance.max(d);
        assert!(
            d < 1e-8 * curve.length(),
            "projection mismatch {p:?}, C++ {}",
            f(&v, 18)
        );
        let offset = curve.offset_position_at(f(&v, 8), f(&v, 9)).unwrap();
        let error = (offset.x - f(&v, 19)).hypot(offset.y - f(&v, 20));
        max_offset = max_offset.max(error);
        assert!(error < 1e-10 * curve.length());
        count += 1;
    }
    assert_eq!(count, 64);
    println!(
        "Geometry: {count} cases, max distance difference {max_distance:e}, offset difference {max_offset:e}, max bbox conservatism gap {max_box_gap:e}"
    );
}

#[test]
fn upstream_biarc_comparison() {
    use clothoid::Biarc;
    let mut count = 0;
    let mut max_difference = 0.0_f64;
    for line in include_str!("data/upstream_biarc.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[6], "ok");
        let curve = Biarc::fit_g1(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            Pose::new(f(&v, 3), f(&v, 4), f(&v, 5)),
        )
        .unwrap();
        let values = [
            curve.length(),
            curve.arcs()[0].length(),
            curve.arcs()[1].length(),
            curve.arcs()[0].initial_curvature(),
            curve.arcs()[1].initial_curvature(),
        ];
        for (i, &value) in values.iter().enumerate() {
            let d = (value - f(&v, 7 + i)).abs();
            max_difference = max_difference.max(d);
            assert!(d < 1e-10, "biarc disparity {v:?}");
        }
        count += 1;
    }
    assert_eq!(count, 81);
    println!("Biarc: {count} cases, max parameter difference {max_difference:e}");
}

#[test]
fn upstream_intersection_comparison() {
    let mut count = 0;
    let mut max_difference = 0.0_f64;
    for line in include_str!("data/upstream_intersections.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let build = |offset: usize| {
            Clothoid::new(
                Pose::new(f(&v, offset), f(&v, offset + 1), f(&v, offset + 2)),
                f(&v, offset + 3),
                f(&v, offset + 4),
                f(&v, offset + 5),
            )
            .unwrap()
        };
        let (a, b) = (build(0), build(6));
        assert_eq!(v[12], "ok");
        let hits = a.intersections(&b).unwrap();
        assert_eq!(hits.len(), v[13].parse::<usize>().unwrap());
        if !v[14].is_empty() {
            for (hit, pair) in hits.iter().zip(v[14].split(';')) {
                let (s, t) = pair.split_once(':').unwrap();
                let error = (hit.s - s.parse::<f64>().unwrap())
                    .abs()
                    .max((hit.other_s - t.parse::<f64>().unwrap()).abs());
                max_difference = max_difference.max(error);
                assert!(error < 1e-9);
            }
        }
        count += 1;
    }
    assert_eq!(count, 20);
    println!("Intersections: {count} cases, max parameter difference {max_difference:e}");
}

#[test]
fn upstream_offset_projection_comparison() {
    use clothoid::Point;
    let mut count = 0;
    let mut matching = 0;
    let mut largest_improvement = 0.0_f64;
    let mut largest_matching_error = 0.0_f64;
    for line in include_str!("data/upstream_offset_projection.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[9], "ok");
        let base = Clothoid::new(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            f(&v, 3),
            f(&v, 4),
            f(&v, 5),
        )
        .unwrap();
        let offset = base.offset(f(&v, 6)).unwrap();
        let q = Point::new(f(&v, 7), f(&v, 8));
        let p = offset.project(q).unwrap();
        let scale = offset.length().max(base.length()).max(1.);
        let evaluated = offset
            .position_at(offset.offset_parameter(f(&v, 10)).unwrap())
            .unwrap();
        let eval_error = (evaluated.x - f(&v, 14)).hypot(evaluated.y - f(&v, 15));
        assert!(eval_error < 1e-10 * scale);
        // Upstream's returned x/y and s can be inconsistent after
        // clamping or reaching its iterations limit. Compare the actual
        // curve point at its returned base parameter, not stale x/y.
        let cpp_distance = (q.x - evaluated.x).hypot(q.y - evaluated.y);
        let verified = offset.project_with_tolerance(q, 1e-11 * scale).unwrap();
        assert!(
            (p.distance - verified.distance).abs() < 1e-9 * scale,
            "{v:?}: {p:?} vs {verified:?}"
        );
        assert!(
            p.distance <= cpp_distance + 1e-8 * scale,
            "{v:?}: {p:?} vs {cpp_distance}"
        );
        let delta = cpp_distance - p.distance;
        if delta.abs() < 1e-8 * scale {
            matching += 1;
            largest_matching_error = largest_matching_error.max(delta.abs());
        } else {
            largest_improvement = largest_improvement.max(delta);
            // Independent dense sampling confirms the lower distance
            // instead of treating the upstream candidate as ground truth.
            let dense = (0..=10_000)
                .map(|j| {
                    let x = base
                        .offset_position_at(base.length() * j as f64 / 10_000., offset.distance())
                        .unwrap();
                    (q.x - x.x).hypot(q.y - x.y)
                })
                .fold(f64::INFINITY, f64::min);
            assert!(p.distance <= dense + 1e-9 * scale);
            assert!(dense - p.distance < 1e-5 * scale);
        }
        count += 1;
    }
    assert_eq!(count, 32);
    println!(
        "Offset projection: {matching}/{count} agree at distance tolerance, max matching error {largest_matching_error:e}; largest distance decrease {largest_improvement:e}"
    );
}

#[test]
fn upstream_offset_intersection_comparison() {
    let mut count = 0;
    let mut contacts = 0;
    let mut max_difference = 0.0_f64;
    for line in include_str!("data/upstream_offset_intersections.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[14], "ok");
        let build = |i| {
            Clothoid::new(
                Pose::new(f(&v, i), f(&v, i + 1), f(&v, i + 2)),
                f(&v, i + 3),
                f(&v, i + 4),
                f(&v, i + 5),
            )
            .unwrap()
            .offset(f(&v, i + 6))
            .unwrap()
        };
        let (a, b) = (build(0), build(7));
        let hits = a.intersections(&b).unwrap();
        assert_eq!(
            hits.len(),
            v[15].parse::<usize>().unwrap(),
            "{v:?}, {hits:?}"
        );
        if !v[16].is_empty() {
            for (hit, pair) in hits.iter().zip(v[16].split(';')) {
                let (s, t) = pair.split_once(':').unwrap();
                let error = (a.base_parameter(hit.s).unwrap() - s.parse::<f64>().unwrap())
                    .abs()
                    .max(
                        (b.base_parameter(hit.other_s).unwrap() - t.parse::<f64>().unwrap()).abs(),
                    );
                max_difference = max_difference.max(error);
                assert!(error < 1e-8, "{v:?}, {hit:?}, {error}");
                contacts += 1;
            }
        }
        count += 1;
    }
    assert_eq!(count, 16);
    println!(
        "Offset intersections: {count} cases, {contacts} contacts, max base-parameter discrepancy {max_difference:e}"
    );
}

#[test]
fn upstream_g2_alternative_comparison() {
    use clothoid::{CompositeCurve, Error, fit_g2_clc, fit_g2_two_arc};
    type Solver = fn(CurveSample, CurveSample) -> Result<CompositeCurve, Error>;
    for (name, data, fit, nsegments) in [
        (
            "Two-arc",
            include_str!("data/upstream_g2_two_arc.csv"),
            fit_g2_two_arc as Solver,
            2,
        ),
        (
            "CLC",
            include_str!("data/upstream_g2_clc.csv"),
            fit_g2_clc as Solver,
            3,
        ),
    ] {
        let mut count = 0;
        let mut matched = 0;
        let mut upstream_failed = 0;
        let mut additional = 0;
        let mut max_length = 0.0_f64;
        let mut max_segment = 0.0_f64;
        let mut max_end = 0.0_f64;
        for line in data.lines().skip(1) {
            let v: Vec<_> = line.split(',').collect();
            let start = CurveSample {
                pose: Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
                curvature: f(&v, 3),
            };
            let end = CurveSample {
                pose: Pose::new(f(&v, 4), f(&v, 5), f(&v, 6)),
                curvature: f(&v, 7),
            };
            let chord = (end.pose.position.x - start.pose.position.x)
                .hypot(end.pose.position.y - start.pose.position.y);
            count += 1;
            let rust = fit(start, end);
            if v[8] != "ok" {
                upstream_failed += 1;
                if rust.is_err() {
                    continue;
                }
                additional += 1;
                println!("{name}: Rust-only success: {line}");
            }
            let path = rust.unwrap_or_else(|err| panic!("{name} failed {line}: {err:?}"));
            assert_eq!(path.segments().len(), nsegments);
            assert_eq!(path.start(), start);
            assert_eq!(path.continuity(), clothoid::Continuity::G2);
            let actual = path.end().unwrap();
            let e = (actual.pose.position.x - end.pose.position.x)
                .hypot(actual.pose.position.y - end.pose.position.y)
                / chord;
            max_end = max_end.max(e);
            assert!(e < 1e-10, "{name} endpoint {line}: {e}");
            assert!(heading_error(actual.pose.heading, end.pose.heading) < 1e-10);
            assert!((actual.curvature - end.curvature).abs() * chord < 1e-10);
            if nsegments == 3 {
                assert_eq!(path.segments()[1].initial_curvature(), 0.);
                assert_eq!(path.segments()[1].curvature_rate(), 0.);
            }
            if v[8] != "ok" {
                continue;
            }
            matched += 1;
            let cpp_lengths = [f(&v, 9), f(&v, 10), f(&v, 11)];
            let cpp_length = cpp_lengths.iter().sum::<f64>();
            let length_error = (path.length() - cpp_length).abs() / chord;
            max_length = max_length.max(length_error);
            assert!(
                length_error < 1e-8,
                "{name} length mismatch {line}, Rust length {}",
                path.length()
            );
            // In a true single-clothoid solution the split is arbitrary.
            let segments = path.segments();
            let single = nsegments == 2
                && (segments[0].curvature_rate() - segments[1].curvature_rate()).abs()
                    * chord
                    * chord
                    < 1e-8;
            if !single {
                for (i, length) in [(0, cpp_lengths[0]), (nsegments - 1, cpp_lengths[2])] {
                    let d = (segments[i].length() - length).abs() / chord;
                    max_segment = max_segment.max(d);
                    assert!(d < 1e-8, "{name} segment mismatch {line}: {d}");
                }
                if nsegments == 3 {
                    let d = (segments[1].length() - cpp_lengths[1]).abs() / chord;
                    max_segment = max_segment.max(d);
                    assert!(d < 1e-8, "{name} middle mismatch {line}: {d}");
                }
            }
        }
        assert_eq!(count, 90);
        assert_eq!(matched + upstream_failed, count);
        println!(
            "{name}: {matched}/{count} upstream successes matched; {additional} additional valid Rust solutions; max normalized length difference {max_length:e}, segment difference {max_segment:e}, endpoint error {max_end:e}"
        );
    }
}

#[test]
fn upstream_variational_spline_comparison() {
    use clothoid::{ClothoidSpline, Point, SplineMethod, SplineObjective};
    let objectives = [
        SplineObjective::EndpointCurvatureRate,
        SplineObjective::EndpointLength,
        SplineObjective::Length,
        SplineObjective::BendingEnergy,
        SplineObjective::CurvatureRateEnergy,
        SplineObjective::JerkEnergy,
    ];
    let mut count = 0;
    let mut worst_objective = 0.0_f64;
    let mut worst_length = 0.0_f64;
    let mut worst_angle = 0.0_f64;
    for line in include_str!("data/upstream_spline_variational.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let target = v[0].parse::<usize>().unwrap();
        let points: Vec<_> = v[1]
            .split(';')
            .map(|pair| {
                let (x, y) = pair.split_once(':').unwrap();
                Point::new(x.parse().unwrap(), y.parse().unwrap())
            })
            .collect();
        assert_eq!(v[2], "ok");
        let objective = objectives[target - 4];
        let spline = ClothoidSpline::interpolate_optimized(&points, objective)
            .unwrap_or_else(|e| panic!("P{target}: {v:?}: {e:?}"));
        assert_eq!(spline.method(), SplineMethod::SingleClothoid);
        assert_eq!(spline.segments().len(), points.len() - 1);
        let reference = f(&v, 3);
        let actual = spline.objective_value(objective).unwrap();
        let ferror = (actual - reference).abs() / (1. + reference.abs());
        let lerror = (spline.length() - f(&v, 4)).abs() / f(&v, 4);
        let headings: Vec<f64> = v[5].split(';').map(|x| x.parse().unwrap()).collect();
        let mut aerror = 0.0_f64;
        for (i, &s) in spline.waypoint_parameters().iter().enumerate() {
            let state = spline.sample(s).unwrap();
            assert!(
                (state.pose.position.x - points[i].x).hypot(state.pose.position.y - points[i].y)
                    < 1e-10 * spline.length()
            );
            aerror = aerror.max(heading_error(state.pose.heading, headings[i]));
        }
        assert!(ferror < 1e-8, "P{target} objective {actual} != {reference}");
        assert!(lerror < 1e-8, "P{target} length {lerror}");
        assert!(aerror < 1e-7, "P{target} heading {aerror}");
        worst_objective = worst_objective.max(ferror);
        worst_length = worst_length.max(lerror);
        worst_angle = worst_angle.max(aerror);
        count += 1;
    }
    assert_eq!(count, 36);
    println!(
        "Variational: {count} successful cases; max scaled objective difference {worst_objective:e}, relative length difference {worst_length:e}, heading difference {worst_angle:e}"
    );
}

#[test]
fn upstream_optimized_biarc_geometry_comparison() {
    use clothoid::{Biarc, BiarcObjective, BiarcSpline};
    let mut count = 0;
    let mut max_difference = 0.0_f64;
    let mut sums = [0.; 3];
    let mut points = Vec::new();
    let mut group_count = 0;
    for line in include_str!("data/upstream_biarc_optimized_geometry.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let (mode, periodic) = match v[0].strip_prefix("Periodic") {
            Some(mode) => (mode, true),
            None => (v[0], false),
        };
        let interval_count = if periodic { 6 } else { 4 };
        let start = Pose::new(f(&v, 1), f(&v, 2), f(&v, 3));
        let end = Pose::new(f(&v, 4), f(&v, 5), f(&v, 6));
        let curve = Biarc::fit_g1(start, end).unwrap();
        let values = [
            curve.length(),
            curve.arcs()[0].length(),
            curve.arcs()[1].length(),
            curve.arcs()[0].initial_curvature(),
            curve.arcs()[1].initial_curvature(),
        ];
        for (i, &actual) in values.iter().enumerate() {
            let d = (actual - f(&v, 7 + i)).abs();
            max_difference = max_difference.max(d);
            assert!(d < 1e-10, "fixed-heading biarc disparity {v:?}");
        }
        if group_count == 0 {
            points.clear();
            sums = [0.; 3];
            points.push(start.position);
        }
        points.push(end.position);
        let (l0, l1, k0, k1) = (f(&v, 8), f(&v, 9), f(&v, 10), f(&v, 11));
        sums[0] += l0 + l1;
        sums[1] += l0 * k0.abs() + l1 * k1.abs();
        sums[2] += l0 * k0 * k0 + l1 * k1 * k1;
        count += 1;
        group_count += 1;
        if group_count == interval_count {
            let (objective, index) = match mode {
                "Length" => (BiarcObjective::Length, 0),
                "AbsoluteCurvature" => (BiarcObjective::AbsoluteCurvature, 1),
                "BendingEnergy" => (BiarcObjective::BendingEnergy, 2),
                _ => panic!("unexpected objective"),
            };
            let optimized = if periodic {
                BiarcSpline::interpolate_periodic(&points, objective)
            } else {
                BiarcSpline::interpolate_optimized(&points, objective)
            }
            .unwrap();
            assert!((optimized.objective_value(objective) - sums[index]).abs() < 1e-7);
            group_count = 0;
        }
    }
    assert_eq!(count, 30);
    assert_eq!(group_count, 0);
    println!(
        "Optimized biarc geometry: {count} fixed-heading cases; max difference {max_difference:e}"
    );
}

#[test]
fn upstream_singular_offset_projection_comparison() {
    use clothoid::Point;
    let mut count = 0;
    let mut max_position_error = 0.0_f64;
    let mut max_improvement = 0.0_f64;
    let mut improved = 0;
    for line in include_str!("data/upstream_singular_offset_projection.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let base = Clothoid::new(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            f(&v, 3),
            f(&v, 4),
            f(&v, 5),
        )
        .unwrap();
        let offset = base.offset_with_cusps(f(&v, 6)).unwrap();
        let query = Point::new(f(&v, 7), f(&v, 8));
        let mapped = offset
            .offset_parameter(f(&v, 9).clamp(0., base.length()))
            .unwrap();
        let p = offset.position_at(mapped).unwrap();
        let error = (p.x - f(&v, 13)).hypot(p.y - f(&v, 14));
        max_position_error = max_position_error.max(error);
        assert!(error < 1e-10, "offset evaluation error {v:?}");
        let reference_distance = (p.x - query.x).hypot(p.y - query.y);
        let projection = offset.project_with_tolerance(query, 1e-10).unwrap();
        assert!(
            projection.distance <= reference_distance + 1e-9,
            "singular projection {v:?}: {projection:?}"
        );
        let improvement = reference_distance - projection.distance;
        max_improvement = max_improvement.max(improvement);
        if improvement > 1e-9 {
            improved += 1;
        }
        count += 1;
    }
    assert_eq!(count, 16);
    println!(
        "Singular offset projection: {count} cases; max position difference {max_position_error:e}; {improved} closer projections, max improvement {max_improvement:e}"
    );
}

#[test]
fn upstream_singular_offset_intersection_comparison() {
    let mut count = 0;
    let mut contacts = 0;
    let mut max_difference = 0.0_f64;
    for line in include_str!("data/upstream_singular_offset_intersections.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let a = Clothoid::new(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            f(&v, 3),
            f(&v, 4),
            f(&v, 5),
        )
        .unwrap()
        .offset_with_cusps(f(&v, 6))
        .unwrap();
        let b = Clothoid::new(
            Pose::new(f(&v, 7), f(&v, 8), f(&v, 9)),
            f(&v, 10),
            f(&v, 11),
            f(&v, 12),
        )
        .unwrap()
        .offset_with_cusps(f(&v, 13))
        .unwrap();
        let n = v[14].parse::<usize>().unwrap();
        let flat: Vec<f64> = if n == 0 {
            vec![]
        } else {
            v[15].split(';').map(|x| x.parse().unwrap()).collect()
        };
        assert_eq!(flat.len(), 2 * n);
        let mut expected: Vec<(f64, f64)> = Vec::new();
        for pair in flat.as_chunks::<2>().0 {
            let s = a.offset_parameter(pair[0]).unwrap();
            let t = b.offset_parameter(pair[1]).unwrap();
            if !expected
                .iter()
                .any(|&(u, v)| (u - s).abs() < 1e-9 && (v - t).abs() < 1e-9)
            {
                expected.push((s, t));
            }
        }
        let hits = a.intersections(&b).unwrap();
        assert_eq!(hits.len(), expected.len(), "{v:?}: {hits:?}");
        for (s, t) in expected {
            let difference = hits
                .iter()
                .map(|h| (s - h.s).abs().max((t - h.other_s).abs()))
                .fold(f64::INFINITY, f64::min);
            assert!(difference < 1e-8);
            max_difference = max_difference.max(difference);
            contacts += 1;
        }
        count += 1;
    }
    assert_eq!(count, 5);
    println!(
        "Singular offset intersections: {count} cases, {contacts} distinct contacts; max parameter difference {max_difference:e}"
    );
}

#[test]
fn upstream_dubins_comparison() {
    use clothoid::{Dubins, DubinsType};
    let kinds = [
        DubinsType::LSL,
        DubinsType::RSR,
        DubinsType::LSR,
        DubinsType::RSL,
        DubinsType::LRL,
        DubinsType::RLR,
    ];
    let mut count = 0;
    let mut max_length = 0.0_f64;
    let mut max_gradient = 0.0_f64;
    let mut seen = [false; 6];
    for line in include_str!("data/upstream_dubins.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        let p = Dubins::fit(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            Pose::new(f(&v, 3), f(&v, 4), f(&v, 5)),
            f(&v, 6),
        )
        .unwrap();
        let i = v[7].parse::<usize>().unwrap();
        let reference = f(&v, 8);
        let error = (p.length() - reference).abs();
        assert!(
            error < 1e-10,
            "{v:?}, {:?}: {}",
            p.solution_type(),
            p.length()
        );
        assert_eq!(p.solution_type(), kinds[i], "{v:?}");
        seen[i] = true;
        max_length = max_length.max(error);
        for (j, arc) in p.segments().iter().enumerate() {
            let d = (arc.length() - f(&v, 9 + j)).abs();
            assert!(d < 1e-10);
            max_length = max_length.max(d);
        }
        for (j, g) in p.length_gradient().into_iter().enumerate() {
            let d = (g - f(&v, 12 + j)).abs();
            assert!(d < 1e-9, "{v:?}, {g}");
            max_gradient = max_gradient.max(d);
        }
        count += 1;
    }
    assert_eq!(count, 83);
    assert!(seen.iter().all(|&b| b));
    println!(
        "Dubins: {count} cases, largest arc/total length difference {max_length:e}; gradient difference {max_gradient:e}"
    );
}

#[test]
fn upstream_dubins_three_point_comparison() {
    use clothoid::{Dubins3p, Point};
    let mut count = 0;
    let mut max_sample = 0.0_f64;
    let mut max_refined_gap = 0.0_f64;
    let mut max_improvement = 0.0_f64;
    for line in include_str!("data/upstream_dubins3p.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        let a = Pose::new(f(&v, 1), f(&v, 2), f(&v, 3));
        let m = Point::new(f(&v, 4), f(&v, 5));
        let b = Pose::new(f(&v, 6), f(&v, 7), f(&v, 8));
        let k = f(&v, 9);
        let reference = f(&v, 12);
        let path = if v[0] == "0" {
            Dubins3p::fit_sampled(a, m, b, k)
        } else {
            Dubins3p::fit(a, m, b, k)
        }
        .unwrap();
        let delta = path.length() - reference;
        if v[0] == "0" {
            max_sample = max_sample.max(delta.abs());
            assert!(delta.abs() < 1e-7, "sampled {v:?}: {}", path.length());
        } else {
            max_refined_gap = max_refined_gap.max(delta);
            max_improvement = max_improvement.max(-delta);
            assert!(delta < 1e-7, "refined {v:?}: {}", path.length());
        }
        count += 1;
    }
    assert_eq!(count, 16);
    println!(
        "Dubins3p: {count} cases, sample-mode difference {max_sample:e}, max refined gap {max_refined_gap:e}, improvement {max_improvement:e}"
    );
}

#[test]
fn upstream_polyline_comparison() {
    use clothoid::{Point, PolyLine};
    let mut count = 0;
    let mut max_error = 0.0_f64;
    let mut parameter_discrepancies = 0;
    for line in include_str!("data/upstream_polyline.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        let points: Vec<_> = v[0]
            .split(';')
            .map(|p| {
                let (x, y) = p.split_once(':').unwrap();
                Point::new(x.parse().unwrap(), y.parse().unwrap())
            })
            .collect();
        let p = PolyLine::from_points(&points).unwrap();
        let bounds = p.bounding_box().unwrap();
        let q = p.project(Point::new(f(&v, 1), f(&v, 2))).unwrap();
        let x = p.sample(f(&v, 3)).unwrap().pose.position;
        let actual = [
            p.length(),
            bounds.min().x,
            bounds.min().y,
            bounds.max().x,
            bounds.max().y,
            q.s,
            q.point.x,
            q.point.y,
            q.distance,
            x.x,
            x.y,
        ];
        for (i, value) in actual.into_iter().enumerate() {
            let d = (value - f(&v, 4 + i)).abs();
            if i == 5 {
                // Pinned PolyLine.cc's linear scan uses the previous
                // segment index when adding the cumulative parameter.
                if d >= 1e-10 {
                    parameter_discrepancies += 1;
                }
            } else {
                assert!(d < 1e-10, "{v:?}, index {i}, actual={value}");
                max_error = max_error.max(d);
            }
        }
        let evaluated = p.sample(q.s).unwrap().pose.position;
        assert!((evaluated.x - q.point.x).hypot(evaluated.y - q.point.y) < 1e-10);
        count += 1;
    }
    assert_eq!(count, 9);
    println!(
        "Polyline: {count} cases, max difference in length, bounds, sampling and projection point/distance {max_error:e}; {parameter_discrepancies} upstream cumulative parameter discrepancies"
    );
}

#[test]
fn upstream_circle_constructors_comparison() {
    use clothoid::Point;
    let mut count = 0;
    let mut max = 0.0_f64;
    for (three, table) in [
        (false, include_str!("data/upstream_circle_g1.csv")),
        (true, include_str!("data/upstream_circle_three_points.csv")),
    ] {
        for line in table.lines().skip(1) {
            let v: Vec<_> = line.split(',').collect();
            let (curve, index) = if three {
                (
                    Clothoid::fit_circle_three_points(
                        Point::new(f(&v, 0), f(&v, 1)),
                        Point::new(f(&v, 2), f(&v, 3)),
                        Point::new(f(&v, 4), f(&v, 5)),
                    ),
                    6,
                )
            } else {
                (
                    Clothoid::fit_circle_g1(
                        Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
                        Point::new(f(&v, 3), f(&v, 4)),
                    ),
                    5,
                )
            };
            assert_eq!(v[index], "ok");
            let c = curve.unwrap_or_else(|e| panic!("{v:?}: {e}"));
            let differences = [
                (c.length() - f(&v, index + 1)).abs(),
                (c.initial_curvature() - f(&v, index + 2)).abs(),
                heading_error(c.start().heading, f(&v, index + 3)),
                heading_error(c.end().unwrap().pose.heading, f(&v, index + 4)),
            ];
            for d in differences {
                assert!(d < 1e-9, "{v:?}: {d:e}");
                max = max.max(d);
            }
            count += 1;
        }
    }
    assert_eq!(count, 34);
    println!("Circle constructors: {count} cases; maximum parameter difference {max:e}");
}

#[test]
fn upstream_biarc_three_point_comparison() {
    use clothoid::{Biarc, Point};
    let mut count = 0;
    let mut max = 0.0_f64;
    for line in include_str!("data/upstream_biarc_three_points.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[6], "ok");
        let c = Biarc::fit_three_points(
            Point::new(f(&v, 0), f(&v, 1)),
            Point::new(f(&v, 2), f(&v, 3)),
            Point::new(f(&v, 4), f(&v, 5)),
        )
        .unwrap();
        let a = c.arcs()[0];
        let b = c.arcs()[1];
        let values = [
            c.length(),
            a.length(),
            b.length(),
            a.initial_curvature(),
            b.initial_curvature(),
        ];
        for (i, value) in values.into_iter().enumerate() {
            let d = (value - f(&v, 7 + i)).abs();
            assert!(d < 1e-9, "{v:?}: {d:e}");
            max = max.max(d);
        }
        for (i, h) in [
            a.start().heading,
            b.start().heading,
            b.end().unwrap().pose.heading,
        ]
        .into_iter()
        .enumerate()
        {
            let d = heading_error(h, f(&v, 12 + i));
            assert!(d < 1e-9);
            max = max.max(d);
        }
        count += 1;
    }
    assert_eq!(count, 45);
    println!("Three-point biarcs: {count} cases; maximum difference {max:e}");
}

#[test]
fn upstream_forward_endpoint_comparison() {
    use clothoid::Point;
    let mut count = 0;
    let mut incorrect = 0;
    let mut max_reference = 0.0_f64;
    let mut max_error = 0.0_f64;
    for line in include_str!("data/upstream_forward.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[6], "ok");
        let start = Pose::new(f(&v, 0), f(&v, 1), f(&v, 2));
        let k = f(&v, 3);
        let target = Point::new(f(&v, 7), f(&v, 8));
        let c = Clothoid::fit_forward(start, k, target).unwrap();
        let error = (c.length() - f(&v, 5))
            .abs()
            .max((c.curvature_rate() - f(&v, 4)).abs());
        max_error = max_error.max(error);
        assert!(error < 1e-10, "{v:?}: {error:e}");
        assert_eq!(c.initial_curvature(), k);
        let p = c.end().unwrap().pose.position;
        assert!((p.x - target.x).hypot(p.y - target.y) < 1e-10);
        if v[9] == "1" {
            let err = (f(&v, 11) - k).abs();
            if err > 1e-10 {
                incorrect += 1;
            }
            max_reference = max_reference.max(err);
        }
        count += 1;
    }
    assert_eq!(count, 21);
    println!(
        "Forward: {count} independent endpoints; max source parameter difference {max_error:e}; {incorrect} upstream curvature mismatches, max {max_reference:e}"
    );
}

#[test]
fn upstream_g1_list_comparison() {
    use clothoid::{CompositeCurve, Point};
    let mut count = 0;
    let mut max = 0.0_f64;
    for line in include_str!("data/upstream_g1_lists.csv").lines().skip(1) {
        let v: Vec<_> = line.split(',').collect();
        assert_eq!(v[2], "ok");
        let data: Vec<Vec<f64>> = v[1]
            .split(';')
            .map(|s| s.split(':').map(|x| x.parse().unwrap()).collect())
            .collect();
        let c = if v[0] == "0" {
            CompositeCurve::interpolate_g1(
                &data
                    .iter()
                    .map(|p| Point::new(p[0], p[1]))
                    .collect::<Vec<_>>(),
            )
        } else {
            CompositeCurve::from_g1_poses(
                &data
                    .iter()
                    .map(|p| Pose::new(p[0], p[1], p[2]))
                    .collect::<Vec<_>>(),
            )
        }
        .unwrap();
        let expected: Vec<f64> = v[4].split(';').map(|x| x.parse().unwrap()).collect();
        assert_eq!(expected.len(), 4 * c.segments().len());
        assert!((c.length() - f(&v, 3)).abs() < 1e-10);
        for (seg, ref_) in c.segments().iter().zip(expected.as_chunks::<4>().0) {
            for d in [
                (seg.length() - ref_[0]).abs(),
                (seg.initial_curvature() - ref_[1]).abs(),
                (seg.curvature_rate() - ref_[2]).abs(),
                heading_error(seg.start().heading, ref_[3]),
            ] {
                assert!(d < 1e-9, "{v:?}: {d:e}");
                max = max.max(d);
            }
        }
        count += 1;
    }
    assert_eq!(count, 5);
    println!("G1 lists: {count} cases; max segment parameter difference {max:e}");
}

#[test]
fn upstream_differential_geometry_comparison() {
    let mut count = 0;
    let mut max = 0.0_f64;
    let mut jerk_mismatch = 0;
    let mut tangent_third_mismatch = 0;
    let mut iso_third_mismatch = 0;
    let mut snap_mismatch = 0;
    for line in include_str!("data/upstream_differential.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let curve = Clothoid::new(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            f(&v, 3),
            f(&v, 4),
            f(&v, 5),
        )
        .unwrap();
        let d = curve.derivatives_at(f(&v, 6)).unwrap();
        let offset = curve.offset_derivatives_at(f(&v, 6), f(&v, 7)).unwrap();
        let mut values: Vec<f64> = d
            .position_derivatives
            .into_iter()
            .chain(offset.derivatives)
            .flat_map(|p| [p.x, p.y])
            .collect();
        values.extend(curve.heading_change_range().unwrap());
        values.extend(curve.curvature_range().unwrap());
        values.extend([
            curve.heading_total_variation().unwrap(),
            curve.curvature_total_variation().unwrap(),
            curve.integral_curvature2().unwrap(),
        ]);
        let mut tangent_mismatch = false;
        let mut iso_mismatch = false;
        for (i, a) in values.into_iter().enumerate() {
            let error = (a - f(&v, 8 + i)).abs();
            if (i == 6 || i == 7) && curve.curvature_rate() != 0. {
                if error > 1e-10 {
                    tangent_mismatch = true;
                }
            } else if (i == 12 || i == 13) && curve.curvature_rate() != 0. {
                if error > 1e-10 {
                    iso_mismatch = true;
                }
            } else {
                max = max.max(error);
                assert!(error < 1e-10, "{v:?}: {i}, {a:e}, {error:e}");
            }
        }
        if tangent_mismatch {
            tangent_third_mismatch += 1;
        }
        if iso_mismatch {
            iso_third_mismatch += 1;
        }
        if (curve.integral_jerk2().unwrap() - f(&v, 29)).abs() > 1e-10 {
            assert_ne!(curve.curvature_rate(), 0.);
            jerk_mismatch += 1;
        }
        if (curve.integral_snap2().unwrap() - f(&v, 30)).abs() > 1e-10 {
            assert_ne!(curve.curvature_rate(), 0.);
            snap_mismatch += 1;
        }
        count += 1;
    }
    assert_eq!(count, 48);
    println!(
        "Differential geometry: {count} cases; maximum derivative/extrema/variation/bending difference {max:e}; upstream third tangent mismatches {tangent_third_mismatch}, scalar ISO third mismatches {iso_third_mismatch}, jerk mismatches {jerk_mismatch}, snap mismatches {snap_mismatch}"
    );
}

#[test]
fn upstream_g1_fit_derivatives_comparison() {
    let mut count = 0;
    let mut max = 0.0_f64;
    for line in include_str!("data/upstream_g1_derivatives.csv")
        .lines()
        .skip(1)
    {
        let v: Vec<_> = line.split(',').collect();
        let fit = Clothoid::fit_g1_with_derivatives(
            Pose::new(f(&v, 0), f(&v, 1), f(&v, 2)),
            Pose::new(f(&v, 3), f(&v, 4), f(&v, 5)),
        )
        .unwrap();
        let params = [
            fit.length,
            fit.initial_curvature,
            fit.curvature_rate,
            fit.phase_quadratic,
            fit.phase_linear,
        ];
        for (i, p) in params.into_iter().enumerate() {
            for (j, a) in [
                p.gradient[0],
                p.gradient[1],
                p.hessian[0][0],
                p.hessian[0][1],
                p.hessian[1][1],
            ]
            .into_iter()
            .enumerate()
            {
                let d = (a - f(&v, 6 + 5 * i + j)).abs();
                assert!(
                    d < 1e-8,
                    "{v:?}: parameter {i}, derivative {j}, {a:e}, diff {d:e}"
                );
                max = max.max(d);
            }
        }
        count += 1;
    }
    assert_eq!(count, 21);
    println!("G1 fit sensitivities: {count} cases; max first/second derivative difference {max:e}");
}

#[test]
fn upstream_list_completion_comparison() {
    use clothoid::{ClothoidSpline, CompositeCurve, Point};
    let mut worst: f64 = 0.;
    let mut count = 0;
    let mut range_bug = 0;
    let mut missing_index = 0;
    let mut stale_length = 0;
    for row in include_str!("data/upstream_list_completion.csv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split(',').collect();
        let mode = f(&fields, 0) as usize;
        let points: Vec<_> = fields[1]
            .split(';')
            .map(|p| {
                let xy: Vec<_> = p.split(':').collect();
                Point::new(f(&xy, 0), f(&xy, 1))
            })
            .collect();
        let args: Vec<f64> = fields[2]
            .split(';')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(fields[3], "ok");
        let cpp: Vec<f64> = fields[4].split(';').map(|s| s.parse().unwrap()).collect();
        if mode <= 1 {
            let curve = if mode == 0 {
                ClothoidSpline::interpolate_with_endpoint_states(
                    &points, args[0], args[1], args[2], args[3],
                )
                .unwrap()
                .into_composite()
            } else {
                let result = CompositeCurve::interpolate_g1(&points)
                    .unwrap()
                    .smooth_quasi_g2(200, 1e-12)
                    .unwrap();
                assert!(result.converged);
                result.curve
            };
            assert_eq!(curve.segments().len(), cpp[1] as usize);
            let sum = cpp[2..]
                .as_chunks::<4>()
                .0
                .iter()
                .map(|r| r[0])
                .sum::<f64>();
            if mode == 1 && (sum - cpp[0]).abs() > 1e-8 {
                stale_length += 1;
            } else {
                assert!((sum - cpp[0]).abs() < 1e-8);
            }
            let mut error = (curve.length() - sum).abs();
            for (c, r) in curve
                .segments()
                .iter()
                .zip(cpp[2..].as_chunks::<4>().0.iter())
            {
                error = error
                    .max((c.length() - r[0]).abs())
                    .max((c.initial_curvature() - r[1]).abs())
                    .max((c.curvature_rate() - r[2]).abs())
                    .max(heading_error(c.start().heading, r[3]));
            }
            assert!(error < 5e-8, "mode {mode}, error {error}: {row}");
            worst = worst.max(error);
        } else {
            let curve = CompositeCurve::interpolate_g1(&points).unwrap();
            let q = Point::new(args[0], args[1]);
            let p = if mode == 2 {
                curve.project_in_range(q, args[2], args[3]).unwrap()
            } else {
                curve
                    .project_in_segments(q, args[2] as usize, args[3] as usize)
                    .unwrap()
            };
            if mode == 2 && (cpp[0] < args[2] || cpp[0] > args[3]) {
                range_bug += 1;
                assert!((p.projection.s - args[3]).abs() < 1e-12);
            } else {
                let a = p.projection;
                let err = (a.s - cpp[0])
                    .abs()
                    .max((a.point.x - cpp[1]).abs())
                    .max((a.point.y - cpp[2]).abs())
                    .max((a.distance - cpp[3]).abs())
                    .max((a.lateral - cpp[4]).abs());
                assert!(err < 5e-8, "mode {mode}, error {err}: {row}");
                worst = worst.max(err);
                if cpp[5] >= 0. {
                    assert_eq!(p.segment_index, cpp[5] as usize);
                } else {
                    missing_index += 1;
                    assert_eq!(p.segment_index, 0);
                }
            }
        }
        count += 1;
    }
    assert_eq!(
        (count, range_bug, missing_index, stale_length),
        (22, 1, 4, 3)
    );
    println!(
        "List completion: {count} cases, one C++ out-of-range projection, four unassigned indices, three stale cumulative lengths; matching cases max error {worst:e}"
    );
}

#[test]
fn upstream_final_parity_comparison() {
    use clothoid::{CompositeCurve, Dubins, Dubins3p, Point};
    let (mut range, mut ellipse, mut profiles, mut extra_loop) = (0, 0, 0, 0);
    let (mut max_angle, mut max_ellipse, mut max_profile) = (0.0_f64, 0.0_f64, 0.0_f64);
    for row in include_str!("data/upstream_final_parity.csv")
        .lines()
        .skip(1)
    {
        let f: Vec<_> = row.split(',').collect();
        let a: Vec<f64> = f[1].split(';').map(|x| x.parse().unwrap()).collect();
        assert_eq!(f[2], "ok");
        let r: Vec<f64> = f[3].split(';').map(|x| x.parse().unwrap()).collect();
        match f[0] {
            "a" => {
                let begin = Point::new(a[1], a[2]);
                let end = Point::new(a[3], a[4]);
                let angles = if a[0] == 0. {
                    Dubins::range_angles_end(
                        Pose {
                            position: begin,
                            heading: a[5],
                        },
                        end,
                        a[6],
                    )
                } else {
                    Dubins::range_angles_begin(
                        begin,
                        Pose {
                            position: end,
                            heading: a[5],
                        },
                        a[6],
                    )
                }
                .unwrap();
                let cpp = &r[1..];
                assert_eq!(angles.len(), cpp.len(), "{row}: {angles:?}");
                for &theta in cpp {
                    let err = angles
                        .iter()
                        .map(|&angle| heading_error(angle, theta))
                        .fold(f64::INFINITY, f64::min);
                    assert!(err < 1e-8, "{row}: {angles:?}, err {err:e}");
                    max_angle = max_angle.max(err);
                }
                range += 1;
            }
            "V" => {
                let start = Pose::new(a[1], a[2], a[3]);
                let middle = Point::new(a[4], a[5]);
                let end = Pose::new(a[6], a[7], a[8]);
                let path = Dubins3p::fit_ellipse(start, middle, end, a[9]).unwrap();
                let diff = path.length() - r[2];
                assert!(heading_error(path.middle_heading(), r[3]) < 1e-8);
                // The circular case has a known exact solution. The pinned
                // upstream ellipse solver chooses the same middle heading
                // but adds one full turn due to its branch convention.
                if diff.abs() > 1e-8 {
                    extra_loop += 1;
                    assert!((diff + std::f64::consts::TAU).abs() < 1e-10);
                    assert!((path.length() - 2.02).abs() < 1e-10);
                } else {
                    max_ellipse = max_ellipse.max(diff.abs());
                }
                let mid = path.sample(path.middle_parameter()).unwrap().pose;
                let last = path.sample(path.length()).unwrap().pose;
                assert!((mid.position.x - middle.x).hypot(mid.position.y - middle.y) < 1e-10);
                assert!(
                    (last.position.x - end.position.x).hypot(last.position.y - end.position.y)
                        < 1e-10
                );
                ellipse += 1;
            }
            "p" => {
                let s: Vec<_> = a[4..].iter().step_by(2).copied().collect();
                let k: Vec<_> = a[5..].iter().step_by(2).copied().collect();
                let curve =
                    CompositeCurve::from_curvature_profile(Pose::new(a[1], a[2], a[3]), &s, &k)
                        .unwrap();
                let mut err = (curve.length() - r[0]).abs();
                for ((s, state), reference) in curve
                    .nodes()
                    .unwrap()
                    .iter()
                    .zip(r[1..].as_chunks::<5>().0.iter())
                {
                    for (actual, expected) in [
                        *s,
                        state.pose.position.x,
                        state.pose.position.y,
                        state.pose.heading,
                        state.curvature,
                    ]
                    .into_iter()
                    .zip(reference)
                    {
                        err = err.max((actual - expected).abs());
                    }
                }
                assert!(err < 1e-10, "{row}: {err:e}");
                max_profile = max_profile.max(err);
                profiles += 1;
            }
            _ => panic!("unknown case"),
        }
    }
    assert_eq!((range, ellipse, profiles, extra_loop), (46, 8, 5, 1));
    println!(
        "Final parity: {range} angle sets, {ellipse} ellipse paths, {profiles} profiles; one additional C++ circle loop; matching maximum errors angles {max_angle:e}, ellipse length {max_ellipse:e}, profiles {max_profile:e}"
    );
}
