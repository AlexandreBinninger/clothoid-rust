//! Reproducible dependency-free benchmark. Run with cargo bench --bench evaluation.
use clothoid::{
    Clothoid, ClothoidSpline, CompositeCurve, Continuity, CurveSample, Point, Pose, fit_g2,
    fit_g2_clc, fit_g2_fixed_lengths, fit_g2_two_arc,
};
use std::{hint::black_box, time::Instant};

fn measure(mut f: impl FnMut(), iterations: u32) -> f64 {
    for _ in 0..100 {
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

fn main() {
    // Cargo test --all-targets also runs harness-free benchmark binaries.
    // Only collect timings in an optimized build.
    if cfg!(debug_assertions) {
        return;
    }
    // Each curve has unit length, so the phase is q*t² + b*t.
    for (name, q, b, iterations) in [
        ("near-straight", 1e-5, -2e-5, 100_000),
        ("moderate", 6.0, -3.0, 100_000),
        ("oscillatory, no stationary point", 3.0, 2_000.0, 1_000),
        ("oscillatory, stationary point", 2_000.0, -1_500.0, 1_000),
    ] {
        let curve = Clothoid::new(Pose::default(), b, 2.0 * q, 1.0).unwrap();
        let ns = measure(
            || {
                black_box(black_box(&curve).position_at(black_box(1.0)).unwrap());
            },
            iterations,
        );
        println!("{name:36} {ns:12.1} ns/op");
    }
    let start = Pose::new(0.0, 0.0, 0.0);
    let end = Pose::new(4.0, 2.0, 0.8);
    let ns = measure(
        || {
            black_box(Clothoid::fit_g1(black_box(start), black_box(end)).unwrap());
        },
        30_000,
    );
    println!("{:36} {ns:12.1} ns/op", "G1 fitting");
    let start = CurveSample {
        pose: start,
        curvature: 0.0,
    };
    let end = CurveSample {
        pose: end,
        curvature: 0.0,
    };
    let ns = measure(
        || {
            black_box(fit_g2(black_box(start), black_box(end)).unwrap());
        },
        10_000,
    );
    println!("{:36} {ns:12.1} ns/op", "G2 fitting");
    let ns = measure(
        || {
            black_box(fit_g2_fixed_lengths(black_box(start), black_box(end), 0.8, 2.).unwrap());
        },
        10_000,
    );
    println!("{:36} {ns:12.1} ns/op", "G2 fixed outer lengths");

    let a = CurveSample {
        pose: Pose::new(0., 0., -0.4),
        curvature: 1.3,
    };
    let b = CurveSample {
        pose: Pose::new(3.308741647, 1.962437855, 1.445),
        curvature: 1.1,
    };
    let ns = measure(
        || {
            black_box(fit_g2_two_arc(black_box(a), black_box(b)).unwrap());
        },
        10_000,
    );
    println!("{:36} {ns:12.1} ns/op", "G2 two-arc fitting");
    let ns = measure(
        || {
            black_box(fit_g2_clc(black_box(a), black_box(b)).unwrap());
        },
        10_000,
    );
    println!("{:36} {ns:12.1} ns/op", "G2 CLC fitting");

    for (name, k, dk, length) in [
        ("Clothoid projection", -0.2, 0.15, 7.),
        ("Multi-turn projection", 4., 0.25, 20.),
    ] {
        let curve = Clothoid::new(Pose::new(0.2, -0.1, 0.3), k, dk, length).unwrap();
        let ns = measure(
            || {
                black_box(black_box(&curve).project(Point::new(0.4, 0.8)).unwrap());
            },
            2_000,
        );
        println!("{name:36} {ns:12.1} ns/op");
    }
    let ns = measure(
        || {
            // Rebuild both curves to include triangle-index construction.
            let a = Clothoid::new(Pose::new(0., 0., 0.2), 0., 0.8, 7.).unwrap();
            let b = Clothoid::new(Pose::new(0.3, -0.9, 1.4), -0.2, 0.15, 5.).unwrap();
            black_box(black_box(&a).intersections(black_box(&b)).unwrap());
        },
        1_000,
    );
    println!("{:36} {ns:12.1} ns/op", "Clothoid intersection (cold)");
    for n in [32, 128] {
        let points: Vec<_> = (0..=n)
            .map(|i| {
                let x = 8. * i as f64 / n as f64;
                Point::new(x, x.sin())
            })
            .collect();
        let end = 8.0_f64.cos().atan();
        let ns = measure(
            || {
                black_box(
                    ClothoidSpline::interpolate_clamped(
                        black_box(&points),
                        std::f64::consts::FRAC_PI_4,
                        end,
                    )
                    .unwrap(),
                );
            },
            if n == 32 { 500 } else { 100 },
        );
        println!(
            "{:36} {ns:12.1} ns/op",
            format!("Clamped spline ({n} arcs)")
        );
    }
    // Warm query workload: same smooth, clamped waypoint list on both
    // implementations; geometry and broad-phase indices are reused.
    let points: Vec<_> = (0..=256)
        .map(|i| {
            let x = 8. * i as f64 / 256.;
            Point::new(x, x.sin())
        })
        .collect();
    let a = ClothoidSpline::interpolate_clamped(
        &points,
        std::f64::consts::FRAC_PI_4,
        8.0_f64.cos().atan(),
    )
    .unwrap()
    .into_composite();
    let b = CompositeCurve::new(
        [Clothoid::segment_between(Point::new(5.87, -2.), Point::new(5.87, 2.)).unwrap()],
        Continuity::G2,
    )
    .unwrap();
    assert_eq!(a.segments().len(), 256);
    let q = Point::new(5.84, 0.3);
    let p = a.project(q).unwrap();
    assert!((p.point.x - q.x).hypot(p.point.y - q.y) < 1.0);
    assert_eq!(a.intersections(&b).unwrap().len(), 1);
    let ns = measure(
        || {
            black_box(black_box(&a).project(black_box(q)).unwrap());
        },
        2_000,
    );
    println!(
        "{:36} {ns:12.1} ns/op",
        "Spline projection (warm, 256 arcs)"
    );
    let ns = measure(
        || {
            black_box(black_box(&a).intersections(black_box(&b)).unwrap());
        },
        2_000,
    );
    println!(
        "{:36} {ns:12.1} ns/op",
        "Spline intersection (warm, 256 arcs)"
    );
}
