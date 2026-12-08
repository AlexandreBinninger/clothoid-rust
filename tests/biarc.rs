use clothoid::{Biarc, BiarcSpline, Continuity, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}
fn verify(start: Pose, end: Pose, curve: &Biarc) {
    assert_eq!(curve.start(), start);
    let state = curve.end().unwrap();
    close(state.pose.position.x, end.position.x, 1e-9);
    close(state.pose.position.y, end.position.y, 1e-9);
    let angle = state.pose.heading - end.heading;
    assert!(angle.sin().abs() < 1e-10 && angle.cos() > 0.);
    assert_eq!(curve.arcs()[0].end().unwrap().pose, curve.arcs()[1].start());
    assert!(curve.arcs().iter().all(|a| a.curvature_rate() == 0.));
}

#[test]
fn line_and_circle_biarcs() {
    let line = Biarc::fit_g1(Pose::default(), Pose::new(4., 0., 0.)).unwrap();
    close(line.length(), 4., 1e-14);
    assert!(line.arcs().iter().all(|a| a.initial_curvature() == 0.));
    let circle = Biarc::fit_g1(Pose::default(), Pose::new(2., 2., FRAC_PI_2)).unwrap();
    close(circle.length(), PI, 1e-12);
    for a in circle.arcs() {
        close(a.initial_curvature(), 0.5, 1e-12);
    }
}

#[test]
fn ordinary_angle_grid() {
    for i in -8..=8 {
        for j in -8..=8 {
            let start = Pose::new(0., 0., i as f64 * 0.35);
            let end = Pose::new(1., 0., j as f64 * 0.35);
            let curve = Biarc::fit_g1(start, end).unwrap();
            verify(start, end, &curve);
        }
    }
    assert_eq!(
        Biarc::fit_g1(Pose::default(), Pose::default()),
        Err(Error::CoincidentEndpoints)
    );
}

#[test]
fn biarc_spline_waypoints() {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.3),
        Point::new(2., 0.8),
        Point::new(3., 0.2),
    ];
    let spline = BiarcSpline::interpolate(&points).unwrap();
    assert_eq!(spline.as_composite().continuity(), Continuity::G1);
    assert_eq!(spline.as_composite().segments().len(), 6);
    for (&s, p) in spline.waypoint_parameters().iter().zip(points) {
        let state = spline.sample(s).unwrap();
        close(state.pose.position.x, p.x, 1e-10);
        close(state.pose.position.y, p.y, 1e-10);
    }
}

#[test]
fn published_biarc_spline_targets() {
    use clothoid::BiarcObjective::*;
    // Waypoints from Bertolazzi, Frego and Biral (2021), Table 2,
    // tests 1, 3 and 5. Compare the unambiguous rounded P1/P3
    // results, and independently check reduction for all objectives.
    type Case = (&'static [(f64, f64)], [Option<f64>; 3]);
    let cases: &[Case] = &[
        (
            &[
                (0., 0.),
                (4., 0.),
                (4., 1.),
                (1., 1.),
                (1., 2.),
                (4., 2.),
                (4., 3.),
                (0., 3.),
            ],
            [Some(18.0747), Some(3. * PI), None],
        ),
        (
            &[
                (1., 10.),
                (2., 10.),
                (3., 10.),
                (4., 10.),
                (5., 10.),
                (6., 10.),
                (7., 10.515),
                (8., 50.),
                (9., 60.),
                (10., 85.),
            ],
            [Some(80.8207), None, Some(0.4647)],
        ),
        (
            &[
                (0., 41.),
                (10., 41.),
                (31., 41.),
                (40.8, 41.),
                (41., 40.8),
                (41., 31.),
                (41., 10.),
                (41., 0.),
            ],
            [None, Some(FRAC_PI_2), None],
        ),
    ];
    for (case, (xy, expected)) in cases.iter().enumerate() {
        let points: Vec<_> = xy.iter().map(|&(x, y)| Point::new(x, y)).collect();
        let initial = BiarcSpline::interpolate(&points).unwrap();
        for (objective, expected) in [Length, AbsoluteCurvature, BendingEnergy]
            .into_iter()
            .zip(expected)
        {
            let spline = BiarcSpline::interpolate_optimized(&points, objective)
                .unwrap_or_else(|e| panic!("case {case}, {objective:?}: {e}"));
            let actual = spline.objective_value(objective);
            if let Some(expected) = expected {
                close(actual, *expected, 2e-4);
            }
            println!("case {case} {objective:?}: {actual:.9}");
            assert!(actual <= initial.objective_value(objective) + 1e-8);
            for (&s, p) in spline.waypoint_parameters().iter().zip(&points) {
                let q = spline.sample(s).unwrap().pose.position;
                close(q.x, p.x, 1e-8);
                close(q.y, p.y, 1e-8);
            }
        }
    }
}

#[test]
fn optimized_biarc_lines_and_invalid_points() {
    use clothoid::BiarcObjective::*;
    let a = Point::new(1., 2.);
    let b = Point::new(4., 6.);
    for objective in [Length, AbsoluteCurvature, BendingEnergy] {
        let spline = BiarcSpline::interpolate_optimized(&[a, b], objective).unwrap();
        close(spline.length(), 5., 1e-12);
        close(spline.objective_value(AbsoluteCurvature), 0., 1e-12);
        close(spline.objective_value(BendingEnergy), 0., 1e-12);
        assert_eq!(
            BiarcSpline::interpolate_optimized(&[a, a], objective),
            Err(Error::CoincidentEndpoints)
        );
        assert_eq!(
            BiarcSpline::interpolate_optimized(&[a, b, a], objective),
            Err(Error::NoConvergence)
        );
        assert_eq!(
            BiarcSpline::interpolate_optimized(&[a], objective),
            Err(Error::InsufficientPoints)
        );
    }
}

#[test]
fn optimized_biarcs_are_locally_stationary_and_scale_invariant() {
    use clothoid::BiarcObjective::*;
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.3),
        Point::new(2., 1.2),
        Point::new(3., 0.2),
        Point::new(4.5, 0.5),
    ];
    let scaled = points.map(|p| Point::new(-3. * p.y + 8., 3. * p.x - 2.));
    for (objective, scale) in [
        (Length, 3.),
        (AbsoluteCurvature, 1.),
        (BendingEnergy, 1. / 3.),
    ] {
        let spline = BiarcSpline::interpolate_optimized(&points, objective).unwrap();
        let transformed = BiarcSpline::interpolate_optimized(&scaled, objective).unwrap();
        let value = spline.objective_value(objective);
        close(transformed.objective_value(objective), value * scale, 1e-8);
        let mut poses: Vec<_> = spline
            .waypoint_parameters()
            .iter()
            .zip(points)
            .map(|(&s, position)| Pose {
                position,
                heading: spline.sample(s).unwrap().pose.heading,
            })
            .collect();
        // Independent evaluation through the actual arc geometry.
        for i in 0..poses.len() {
            let h = poses[i].heading;
            for delta in [-1e-4, 1e-4] {
                poses[i].heading = h + delta;
                let candidate = BiarcSpline::from_poses(&poses)
                    .unwrap()
                    .objective_value(objective);
                assert!(candidate + 1e-8 >= value, "{objective:?}, knot {i}");
            }
            poses[i].heading = h;
        }
    }
}

#[test]
fn optimized_biarc_large_spline() {
    use clothoid::BiarcObjective::*;
    let points: Vec<_> = (0..700)
        .map(|i| {
            let x = i as f64 * 0.03;
            Point::new(x, x.sin())
        })
        .collect();
    let initial = BiarcSpline::interpolate(&points).unwrap();
    for objective in [Length, AbsoluteCurvature, BendingEnergy] {
        let spline = BiarcSpline::interpolate_optimized(&points, objective).unwrap();
        assert_eq!(spline.as_composite().segments().len(), 1398);
        assert!(spline.objective_value(objective) <= initial.objective_value(objective) + 1e-8);
    }
}

fn verify_periodic(spline: &BiarcSpline, points: &[Point], winding: f64) {
    assert_eq!(spline.as_composite().continuity(), Continuity::G1);
    assert_eq!(spline.as_composite().segments().len(), 2 * points.len());
    assert_eq!(spline.waypoint_parameters().len(), points.len() + 1);
    for (&s, p) in spline
        .waypoint_parameters()
        .iter()
        .zip(points.iter().chain(points.first()))
    {
        let q = spline.sample(s).unwrap().pose.position;
        close(q.x, p.x, 1e-9);
        close(q.y, p.y, 1e-9);
    }
    // Heading values can differ by a full turn across explicitly
    // constructed arcs. Measure total signed curvature instead.
    let turning = spline
        .as_composite()
        .segments()
        .iter()
        .map(|arc| arc.initial_curvature() * arc.length())
        .sum::<f64>();
    close(turning, winding, 1e-9);
    let a = spline.sample(0.).unwrap().pose.heading;
    let b = spline.sample(spline.length()).unwrap().pose.heading;
    assert!((b - a).sin().abs() < 1e-10 && (b - a).cos() > 0.);
}

#[test]
fn periodic_biarcs_on_circles_in_both_directions() {
    use clothoid::BiarcObjective::*;
    use std::f64::consts::TAU;
    for count in [3, 4, 9, 16] {
        for sign in [-1., 1.] {
            let mut points: Vec<_> = (0..count)
                .map(|i| {
                    let t = sign * TAU * i as f64 / count as f64;
                    Point::new(2. * t.cos(), 2. * t.sin())
                })
                .collect();
            for objective in [Length, AbsoluteCurvature, BendingEnergy] {
                let spline = BiarcSpline::interpolate_periodic(&points, objective).unwrap();
                verify_periodic(&spline, &points, sign * TAU);
                close(spline.length(), 2. * TAU, 1e-9);
                close(spline.objective_value(AbsoluteCurvature), TAU, 1e-9);
                close(spline.objective_value(BendingEnergy), TAU / 2., 1e-9);
                points.push(points[0]);
                let repeated = BiarcSpline::interpolate_periodic(&points, objective).unwrap();
                assert_eq!(spline, repeated);
                points.pop();
            }
        }
    }
}

#[test]
fn periodic_biarcs_stationarity_and_cyclic_reindexing() {
    use clothoid::BiarcObjective::*;
    use std::f64::consts::TAU;
    let mut points = [
        Point::new(0., 0.),
        Point::new(2., -0.4),
        Point::new(3., 0.9),
        Point::new(2.6, 2.1),
        Point::new(0.4, 2.7),
        Point::new(-0.7, 1.0),
    ];
    for objective in [Length, AbsoluteCurvature, BendingEnergy] {
        let spline = BiarcSpline::interpolate_periodic(&points, objective).unwrap();
        verify_periodic(&spline, &points, TAU);
        let value = spline.objective_value(objective);
        points.rotate_left(2);
        let shifted = BiarcSpline::interpolate_periodic(&points, objective).unwrap();
        close(shifted.objective_value(objective), value, 1e-7);
        points.rotate_right(2);
        let mut poses: Vec<_> = spline
            .waypoint_parameters()
            .iter()
            .take(points.len())
            .zip(points)
            .map(|(&s, position)| Pose {
                position,
                heading: spline.sample(s).unwrap().pose.heading,
            })
            .collect();
        // Perturb one periodic knot, including the shared seam.
        for i in 0..poses.len() {
            let h = poses[i].heading;
            for delta in [-1e-4, 1e-4] {
                poses[i].heading = h + delta;
                poses.push(poses[0]);
                let candidate = BiarcSpline::from_poses(&poses)
                    .unwrap()
                    .objective_value(objective);
                assert!(
                    candidate + 1e-8 >= value,
                    "{objective:?}, knot {i}: {candidate} < {value}"
                );
                poses.pop();
            }
            poses[i].heading = h;
        }
    }
}

#[test]
fn periodic_biarcs_zero_winding_and_invalid_input() {
    use clothoid::BiarcObjective::*;
    use std::f64::consts::TAU;
    let points: Vec<_> = (0..20)
        .map(|i| {
            let t = TAU * i as f64 / 20.;
            Point::new(2. * t.sin(), (2. * t).sin())
        })
        .collect();
    let reverse = [
        Point::new(0., 0.),
        Point::new(1., 0.),
        Point::new(0.5, 0.),
        Point::new(0., 1.),
    ];
    for objective in [Length, AbsoluteCurvature, BendingEnergy] {
        let spline = BiarcSpline::interpolate_periodic(&points, objective).unwrap();
        verify_periodic(&spline, &points, 0.);
        assert_eq!(
            BiarcSpline::interpolate_periodic(&points[..2], objective),
            Err(Error::InsufficientPoints)
        );
        assert_eq!(
            BiarcSpline::interpolate_periodic(&reverse, objective),
            Err(Error::NoConvergence)
        );
        assert_eq!(
            BiarcSpline::interpolate_periodic(&[points[0], points[1], points[1]], objective),
            Err(Error::CoincidentEndpoints)
        );
    }
}

#[test]
fn periodic_biarcs_large_ellipse() {
    use clothoid::BiarcObjective::*;
    use std::f64::consts::TAU;
    let points: Vec<_> = (0..700)
        .map(|i| {
            let t = TAU * i as f64 / 700.;
            Point::new(3. * t.cos(), 2. * t.sin())
        })
        .collect();
    for objective in [Length, AbsoluteCurvature, BendingEnergy] {
        let spline = BiarcSpline::interpolate_periodic(&points, objective).unwrap();
        verify_periodic(&spline, &points, TAU);
    }
}
