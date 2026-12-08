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
    let mut max_length_ratio: f64 = 0.0;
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
        let path = fit_g2(start, end).unwrap_or_else(|e| panic!("{start:?} -> {end:?}: {e:?}"));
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
        max_length_ratio = max_length_ratio.max(path.length() / f(&v, 9));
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
        "G2: {count} successful fits, max normalized endpoint error {max_error:e}, maximum Rust/C++ length ratio {max_length_ratio:.4}; C++ max normalized join error {cpp_join_error:e}"
    );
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
