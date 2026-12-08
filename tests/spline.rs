use clothoid::{
    Clothoid, ClothoidSpline, Continuity, CurveSample, Error, Point, Pose, SplineMethod,
};
use std::f64::consts::TAU;

fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual:e} != {expected:e} (tol {tol:e})"
    );
}

fn point_close(a: Point, b: Point, tol: f64) {
    close(a.x, b.x, tol);
    close(a.y, b.y, tol);
}

fn verify_waypoints(spline: &ClothoidSpline, points: &[Point], tol: f64) {
    assert_eq!(spline.waypoint_parameters().len(), points.len());
    assert_eq!(spline.waypoint_parameters()[0], 0.0);
    assert_eq!(
        *spline.waypoint_parameters().last().unwrap(),
        spline.length()
    );
    assert!(spline.waypoint_parameters().windows(2).all(|p| p[1] > p[0]));
    for (&s, &p) in spline.waypoint_parameters().iter().zip(points) {
        point_close(spline.sample(s).unwrap().pose.position, p, tol);
    }
    for pair in spline.segments().windows(2) {
        let left = pair[0].end().unwrap();
        let right = pair[1].sample(0.0).unwrap();
        point_close(left.pose.position, right.pose.position, tol);
        close((left.pose.heading - right.pose.heading).sin(), 0.0, 1e-10);
        assert!((left.pose.heading - right.pose.heading).cos() > 0.0);
        close(left.curvature, right.curvature, 1e-9);
    }
}

#[test]
fn natural_collinear_spline() {
    let points = [
        Point::new(1., 2.),
        Point::new(3., 2.),
        Point::new(3.2, 2.),
        Point::new(7., 2.),
    ];
    let spline = ClothoidSpline::interpolate(&points).unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    assert_eq!(spline.segments().len(), points.len() - 1);
    verify_waypoints(&spline, &points, 1e-12);
    close(spline.length(), 6.0, 1e-12);
    for segment in spline.segments() {
        close(segment.initial_curvature(), 0.0, 1e-12);
        close(segment.curvature_rate(), 0.0, 1e-12);
    }
}

#[test]
fn natural_nonuniform_curved_spline() {
    let points = [
        Point::new(0.0, 0.0),
        Point::new(0.4, 0.15),
        Point::new(1.8, 0.8),
        Point::new(2.4, 0.5),
        Point::new(4., -0.2),
        Point::new(5., 0.3),
    ];
    let spline = ClothoidSpline::interpolate(&points).unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    verify_waypoints(&spline, &points, 1e-10);
    close(spline.start().curvature, 0.0, 1e-10);
    close(spline.end().unwrap().curvature, 0.0, 1e-10);
}

#[test]
fn clamped_reconstructs_known_clothoid() {
    let original = Clothoid::new(Pose::new(2.0, -1.0, -0.3), 0.2, -0.07, 6.0).unwrap();
    let parameters = [0.0, 0.8, 2.0, 2.5, 4.3, 6.0];
    let points: Vec<_> = parameters
        .iter()
        .map(|&s| original.position_at(s).unwrap())
        .collect();
    let spline = ClothoidSpline::interpolate_clamped(
        &points,
        original.start().heading,
        original.end().unwrap().pose.heading,
    )
    .unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    verify_waypoints(&spline, &points, 1e-10);
    close(spline.length(), original.length(), 1e-10);
    for (s, &t) in spline.waypoint_parameters().iter().zip(&parameters) {
        close(*s, t, 1e-10);
        let a = spline.sample(*s).unwrap();
        let b = original.sample(t).unwrap();
        close(a.curvature, b.curvature, 1e-10);
        close((a.pose.heading - b.pose.heading).sin(), 0.0, 1e-10);
    }
}

#[test]
fn periodic_circle_and_closure() {
    let mut points: Vec<_> = (0..12)
        .map(|i| {
            let theta = TAU * i as f64 / 12.0;
            Point::new(2.0 * theta.cos(), 2.0 * theta.sin())
        })
        .collect();
    let spline = ClothoidSpline::interpolate_periodic(&points).unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    assert_eq!(spline.segments().len(), points.len());
    assert!(spline.as_composite().is_closed(Continuity::G2).unwrap());
    points.push(points[0]);
    verify_waypoints(&spline, &points, 1e-10);
    close(spline.length(), 2.0 * TAU, 1e-10);
    for arc in spline.segments() {
        close(arc.initial_curvature(), 0.5, 1e-10);
        close(arc.curvature_rate(), 0.0, 1e-10);
    }
    let repeated = ClothoidSpline::interpolate_periodic(&points).unwrap();
    assert_eq!(spline, repeated);
}

#[test]
fn periodic_non_circular_spline() {
    let mut points = vec![
        Point::new(0.0, 0.0),
        Point::new(2.0, 0.0),
        Point::new(3.0, 1.0),
        Point::new(2.0, 3.0),
        Point::new(0.0, 2.0),
        Point::new(-0.5, 0.8),
    ];
    let spline = ClothoidSpline::interpolate_periodic(&points).unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    assert!(spline.as_composite().is_closed(Continuity::G2).unwrap());
    points.push(points[0]);
    verify_waypoints(&spline, &points, 1e-10);
}

#[test]
fn prescribed_g2_waypoint_states() {
    let states = [
        CurveSample {
            pose: Pose::new(0.0, 0.0, 0.0),
            curvature: 0.0,
        },
        CurveSample {
            pose: Pose::new(2.0, 1.0, 0.6),
            curvature: 0.2,
        },
        CurveSample {
            pose: Pose::new(4.0, 1.5, -0.2),
            curvature: -0.3,
        },
        CurveSample {
            pose: Pose::new(6.0, 0.0, -0.4),
            curvature: 0.0,
        },
    ];
    let spline = ClothoidSpline::from_samples(&states).unwrap();
    assert_eq!(spline.method(), SplineMethod::Hermite);
    assert_eq!(spline.segments().len(), 3 * (states.len() - 1));
    for (i, &s) in spline.waypoint_parameters().iter().enumerate() {
        let state = spline.sample(s).unwrap();
        point_close(state.pose.position, states[i].pose.position, 1e-10);
        close(
            (state.pose.heading - states[i].pose.heading).sin(),
            0.0,
            1e-10,
        );
        close(state.curvature, states[i].curvature, 1e-10);
    }
}

#[test]
fn longer_smooth_spline() {
    let points: Vec<_> = (0..=200)
        .map(|i| {
            let x = i as f64 / 10.0;
            Point::new(x, x.sin())
        })
        .collect();
    let spline = ClothoidSpline::interpolate(&points).unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    verify_waypoints(&spline, &points, 1e-10);
    assert_eq!(spline.segments().len(), 200);
}

#[test]
fn invalid_spline_data() {
    let p = Point::default();
    let q = Point::new(1.0, 0.0);
    assert_eq!(
        ClothoidSpline::interpolate(&[p]),
        Err(Error::InsufficientPoints)
    );
    assert_eq!(
        ClothoidSpline::interpolate(&[p, p]),
        Err(Error::CoincidentEndpoints)
    );
    assert_eq!(
        ClothoidSpline::interpolate_periodic(&[p, q]),
        Err(Error::InsufficientPoints)
    );
    assert_eq!(
        ClothoidSpline::interpolate_clamped(&[p, q], 0.0, f64::NAN),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(
        ClothoidSpline::interpolate(&[p, Point::new(f64::INFINITY, 0.0)]),
        Err(Error::NonFiniteInput)
    );
}

#[test]
fn sharp_turns_use_g2_fallback() {
    // Near reversal: the constrained single-arc family is difficult here.
    let points = [
        Point::new(0.0, 0.0),
        Point::new(1.0, 0.0),
        Point::new(0.0, 0.02),
        Point::new(2.0, 0.02),
    ];
    let spline = ClothoidSpline::interpolate(&points).unwrap();
    assert_eq!(spline.method(), SplineMethod::Hermite);
    assert_eq!(spline.segments().len(), 9);
    verify_waypoints(&spline, &points, 1e-9);
    close(spline.start().curvature, 0.0, 1e-10);
    close(spline.end().unwrap().curvature, 0.0, 1e-10);
}

#[test]
fn spline_is_scale_and_rotation_invariant() {
    let points = [
        Point::new(0.0, 0.0),
        Point::new(1.0, 0.2),
        Point::new(3.0, 0.7),
        Point::new(4.0, 0.1),
    ];
    let reference = ClothoidSpline::interpolate(&points).unwrap();
    let rotation = 0.7_f64;
    for scale in [1e-6, 1e6] {
        let transformed: Vec<_> = points
            .iter()
            .map(|p| {
                Point::new(
                    scale * (p.x * rotation.cos() - p.y * rotation.sin()),
                    scale * (p.x * rotation.sin() + p.y * rotation.cos()),
                )
            })
            .collect();
        let spline = ClothoidSpline::interpolate(&transformed).unwrap();
        assert_eq!(spline.method(), SplineMethod::SingleClothoid);
        close(spline.length() / scale, reference.length(), 1e-10);
        for (a, b) in reference.segments().iter().zip(spline.segments()) {
            close(a.initial_curvature(), b.initial_curvature() * scale, 1e-10);
            close(
                a.curvature_rate(),
                b.curvature_rate() * scale * scale,
                1e-10,
            );
        }
    }
}

#[test]
fn variational_objectives_preserve_interpolation_and_continuity() {
    use clothoid::SplineObjective;
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.5),
        Point::new(2.5, 1.2),
        Point::new(4., 0.3),
        Point::new(5., 0.6),
    ];
    let natural = ClothoidSpline::interpolate(&points).unwrap();
    for objective in [
        SplineObjective::EndpointCurvatureRate,
        SplineObjective::EndpointLength,
        SplineObjective::Length,
        SplineObjective::BendingEnergy,
        SplineObjective::CurvatureRateEnergy,
        SplineObjective::JerkEnergy,
    ] {
        let curve = ClothoidSpline::interpolate_optimized(&points, objective)
            .unwrap_or_else(|e| panic!("{objective:?}: {e:?}"));
        assert_eq!(curve.method(), SplineMethod::SingleClothoid);
        assert_eq!(curve.segments().len(), points.len() - 1);
        for (&s, &p) in curve.waypoint_parameters().iter().zip(&points) {
            let q = curve.sample(s).unwrap().pose.position;
            assert!((p.x - q.x).hypot(p.y - q.y) < 1e-10);
        }
        let actual = curve.objective_value(objective).unwrap();
        let initial = natural.objective_value(objective).unwrap();
        assert!(
            actual <= initial + 1e-10 * (1. + initial),
            "{objective:?} {actual} > {initial}"
        );
    }
}

#[test]
fn variational_scale_and_rigid_transform_invariance() {
    use clothoid::SplineObjective;
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.5),
        Point::new(2.5, 1.2),
        Point::new(4., 0.3),
        Point::new(5., 0.6),
    ];
    let angle = 0.7_f64;
    for (objectif, power) in [
        (SplineObjective::EndpointCurvatureRate, -4),
        (SplineObjective::EndpointLength, 1),
        (SplineObjective::Length, 1),
        (SplineObjective::BendingEnergy, -1),
        (SplineObjective::CurvatureRateEnergy, -3),
        (SplineObjective::JerkEnergy, -3),
    ] {
        let original = ClothoidSpline::interpolate_optimized(&points, objectif).unwrap();
        for scale in [0.01_f64, 100.] {
            let transformed = points.map(|p| {
                Point::new(
                    scale * (p.x * angle.cos() - p.y * angle.sin() + 1.),
                    scale * (p.x * angle.sin() + p.y * angle.cos() - 2.),
                )
            });
            let fit = ClothoidSpline::interpolate_optimized(&transformed, objectif).unwrap();
            let f = original.objective_value(objectif).unwrap();
            let g = fit.objective_value(objectif).unwrap() / scale.powi(power);
            close(f, g, 1e-8 * (1. + f));
            close(original.length(), fit.length() / scale, 1e-7);
        }
    }
}

#[test]
fn variational_collinear_and_invalid_inputs() {
    use clothoid::SplineObjective;
    let points = [Point::new(0., 0.), Point::new(1., 0.), Point::new(3., 0.)];
    for objective in [
        SplineObjective::EndpointCurvatureRate,
        SplineObjective::EndpointLength,
        SplineObjective::Length,
        SplineObjective::BendingEnergy,
        SplineObjective::CurvatureRateEnergy,
        SplineObjective::JerkEnergy,
    ] {
        let curve = ClothoidSpline::interpolate_optimized(&points, objective).unwrap();
        close(curve.length(), 3., 1e-12);
        let expected = if matches!(
            objective,
            SplineObjective::Length | SplineObjective::EndpointLength
        ) {
            3.
        } else {
            0.
        };
        close(curve.objective_value(objective).unwrap(), expected, 1e-12);
    }
    let two = ClothoidSpline::interpolate_optimized(&points[..2], SplineObjective::EndpointLength)
        .unwrap();
    close(two.length(), 1., 1e-12);
    close(
        two.objective_value(SplineObjective::EndpointLength)
            .unwrap(),
        2.,
        1e-12,
    );
    assert_eq!(
        ClothoidSpline::interpolate_optimized(&points[..1], SplineObjective::Length),
        Err(Error::InsufficientPoints)
    );
    assert_eq!(
        ClothoidSpline::interpolate_optimized(&[points[0]; 2], SplineObjective::Length),
        Err(Error::CoincidentEndpoints)
    );
}

#[test]
fn prescribed_curvature_reconstructs_known_spiral() {
    let original = Clothoid::new(Pose::new(2., -1., -0.3), 0.2, -0.07, 6.).unwrap();
    let parameters = [0., 0.8, 2., 2.5, 4.3, 6.];
    let points: Vec<_> = parameters
        .iter()
        .map(|&s| original.position_at(s).unwrap())
        .collect();
    let spline = ClothoidSpline::interpolate_with_curvatures(&points, 0.2, -0.22).unwrap();
    assert_eq!(spline.method(), SplineMethod::SingleClothoid);
    verify_waypoints(&spline, &points, 1e-10);
    for (&s, &t) in spline.waypoint_parameters().iter().zip(&parameters) {
        close(s, t, 1e-10);
        close(
            spline.sample(s).unwrap().curvature,
            original.curvature_at(t).unwrap(),
            1e-10,
        );
    }
    assert_eq!(
        ClothoidSpline::interpolate_with_curvatures(&points, f64::NAN, 0.),
        Err(Error::NonFiniteInput)
    );
}

#[test]
fn endpoint_states_keep_all_waypoints() {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.5),
        Point::new(2.5, 1.2),
        Point::new(4., 0.3),
        Point::new(5., 0.6),
    ];
    for n in 2..=points.len() {
        let spline =
            ClothoidSpline::interpolate_with_endpoint_states(&points[..n], 0.3, 0.1, -0.15, -0.2)
                .unwrap();
        verify_waypoints(&spline, &points[..n], 1e-9);
        close(spline.start().pose.heading, 0.3, 1e-10);
        close(spline.start().curvature, 0.1, 1e-10);
        close((spline.end().unwrap().pose.heading + 0.15).sin(), 0., 1e-10);
        close(spline.end().unwrap().curvature, -0.2, 1e-10);
    }
}

#[test]
fn quasi_g2_refits_open_and_closed_lists() {
    use clothoid::CompositeCurve;
    let points = [
        Point::new(0., 0.),
        Point::new(2., 0.),
        Point::new(3., 1.),
        Point::new(2., 3.),
        Point::new(0., 2.),
        Point::new(-0.5, 0.8),
        Point::new(0., 0.),
    ];
    for n in [6, 7] {
        let original = CompositeCurve::interpolate_g1(&points[..n]).unwrap();
        let before = original.smooth_quasi_g2(0, 1e-10).unwrap();
        assert!(before.max_curvature_jump > 1e-3);
        let partial = original.smooth_quasi_g2(1, 1e-10).unwrap();
        assert!(partial.max_curvature_jump < before.max_curvature_jump);
        let result = original.smooth_quasi_g2(100, 1e-10).unwrap();
        assert!(result.converged, "{result:?}");
        assert!(result.max_curvature_jump <= 1e-10);
        assert_eq!(result.curve.segments().len(), n - 1);
        for (&point, segment) in points.iter().zip(result.curve.segments()) {
            point_close(point, segment.start().position, 1e-11);
        }
        point_close(
            result.curve.end().unwrap().pose.position,
            points[n - 1],
            1e-11,
        );
        if n == 7 {
            assert!(result.curve.is_closed(Continuity::G2).unwrap());
        } else {
            close(
                (original.start().pose.heading - result.curve.start().pose.heading).sin(),
                0.,
                1e-12,
            );
            close(
                (original.end().unwrap().pose.heading - result.curve.end().unwrap().pose.heading)
                    .sin(),
                0.,
                1e-12,
            );
        }
    }
}
