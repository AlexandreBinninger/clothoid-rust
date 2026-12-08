use clothoid::{Dubins, DubinsType, Error, Pose};
use std::f64::consts::{FRAC_PI_2, PI};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e}");
}

fn verify(path: &Dubins, start: Pose, end: Pose, k: f64) {
    let a = path.sample(0.).unwrap().pose;
    let b = path.sample(path.length()).unwrap().pose;
    close(a.position.x, start.position.x, 1e-10);
    close(a.position.y, start.position.y, 1e-10);
    close(b.position.x, end.position.x, 1e-10);
    close(b.position.y, end.position.y, 1e-10);
    assert!((a.heading - start.heading).cos() > 1. - 1e-12);
    assert!((b.heading - end.heading).cos() > 1. - 1e-12);
    assert!(
        path.segments()
            .iter()
            .all(|c| c.initial_curvature().abs() <= k && c.curvature_rate() == 0.)
    );
    if path.length() > 0. {
        path.as_composite().unwrap();
    }
}

#[test]
fn dubins_degenerate_line_circle_and_coincident() {
    let start = Pose::default();
    for (end, length) in [
        (Pose::new(4., 0., 0.), 4.),
        (Pose::new(1., 1., FRAC_PI_2), FRAC_PI_2),
        (Pose::new(1., -1., -FRAC_PI_2), FRAC_PI_2),
        (start, 0.),
    ] {
        let p = Dubins::fit(start, end, 1.).unwrap();
        close(p.length(), length, 1e-12);
        verify(&p, start, end, 1.);
    }
    assert_eq!(
        Dubins::fit(start, start, 0.),
        Err(Error::InvalidCurvatureBound)
    );
    let p = Dubins::fit(start, Pose::new(0., 0., PI), 1.).unwrap();
    verify(&p, start, Pose::new(0., 0., PI), 1.);
}

#[test]
fn dubins_angle_grid_all_families() {
    let kinds = [
        DubinsType::LSL,
        DubinsType::RSR,
        DubinsType::LSR,
        DubinsType::RSL,
        DubinsType::LRL,
        DubinsType::RLR,
    ];
    let mut seen = [0; 6];
    for d in [0.05, 0.5, 1., 2., 3., 4., 8.] {
        for i in -8..=8 {
            for j in -8..=8 {
                let start = Pose::new(0., 0., i as f64 * 0.37);
                let end = Pose::new(d, 0., j as f64 * 0.37);
                let p = Dubins::fit(start, end, 1.).unwrap_or_else(|e| panic!("{d} {i} {j}: {e}"));
                verify(&p, start, end, 1.);
                seen[kinds.iter().position(|x| *x == p.solution_type()).unwrap()] += 1;
            }
        }
    }
    assert!(seen.iter().all(|c| *c > 0), "{seen:?}");
}

#[test]
fn dubins_length_gradient() {
    let a = Pose::new(0., 0., 0.4);
    for d in [0.4, 1., 3., 5.] {
        for h in [-2.3, -0.6, 1.3, 2.7] {
            let b = Pose::new(d, 0.2, h);
            let p = Dubins::fit(a, b, 0.8).unwrap();
            let g = p.length_gradient();
            for (i, &gradient) in g.iter().enumerate() {
                let len = |delta| {
                    let (mut a, mut b) = (a, b);
                    if i == 0 {
                        a.heading += delta;
                    } else {
                        b.heading += delta;
                    }
                    Dubins::fit(a, b, 0.8).unwrap()
                };
                let (plus, minus) = (len(1e-5), len(-1e-5));
                if plus.solution_type() == p.solution_type()
                    && minus.solution_type() == p.solution_type()
                {
                    close(gradient, (plus.length() - minus.length()) / 2e-5, 2e-6);
                }
            }
        }
    }
}

#[test]
fn dubins_three_point_straight_and_circle() {
    use clothoid::{Dubins3p, Point};
    let a = Pose::default();
    let p = Dubins3p::fit(a, Point::new(2., 0.), Pose::new(5., 0., 0.), 1.).unwrap();
    close(p.length(), 5., 1e-12);
    close(p.middle_parameter(), 2., 1e-12);
    let theta = 0.73_f64;
    let middle = Point::new(theta.sin(), 1. - theta.cos());
    let end = 2.02_f64;
    let b = Pose::new(end.sin(), 1. - end.cos(), end);
    let p = Dubins3p::fit(a, middle, b, 1.).unwrap();
    close(p.length(), end, 1e-8);
    close(p.middle_heading().cos(), theta.cos(), 1e-8);
    verify(
        &p.legs()[0],
        a,
        Pose {
            position: middle,
            heading: p.middle_heading(),
        },
        1.,
    );
    verify(
        &p.legs()[1],
        Pose {
            position: middle,
            heading: p.middle_heading(),
        },
        b,
        1.,
    );
}

#[test]
fn three_point_refinement_and_geometry() {
    use clothoid::{Dubins3p, Point};
    for (a, m, b, k) in [
        (
            Pose::new(0., 0., 0.4),
            Point::new(1., 1.),
            Pose::new(3., 0.5, -0.7),
            1.,
        ),
        (
            Pose::new(0., 0., 2.1),
            Point::new(0.3, 0.7),
            Pose::new(1.1, 0.2, -2.2),
            0.8,
        ),
        (
            Pose::new(0.2, 0.1, -0.4),
            Point::new(-1., 2.),
            Pose::new(2., 3., 1.2),
            1.3,
        ),
        (
            Pose::new(0., 0., 0.),
            Point::new(0., 0.),
            Pose::new(3., 1., 0.6),
            1.,
        ),
    ] {
        let p = Dubins3p::fit(a, m, b, k).unwrap();
        let sampled = Dubins3p::fit_sampled(a, m, b, k).unwrap();
        assert!(p.length() <= sampled.length() + 1e-9);
        let mid = p.sample(p.middle_parameter()).unwrap().pose;
        close(mid.position.x, m.x, 1e-10);
        close(mid.position.y, m.y, 1e-10);
        let shared = Pose {
            position: m,
            heading: p.middle_heading(),
        };
        verify(&p.legs()[0], a, shared, k);
        verify(&p.legs()[1], shared, b, k);
        let composite = p.as_composite().unwrap();
        close(composite.length(), p.length(), 1e-10);
        let point = p.sample(0.4 * p.length()).unwrap().pose.position;
        close(composite.project(point).unwrap().distance, 0., 1e-8);
    }
}

#[test]
fn public_range_angles_and_sample_count() {
    use clothoid::{Dubins3p, Point};
    let start = Pose::new(0., 0., 0.4);
    let middle = Point::new(1., 1.);
    let end = Pose::new(3., 0.5, -0.7);
    let a = Dubins::range_angles_end(start, middle, 1.).unwrap();
    let b = Dubins::range_angles_begin(middle, end, 1.).unwrap();
    let both = Dubins3p::range_angles(start, middle, end, 1.).unwrap();
    assert!(!both.is_empty());
    assert!(both.windows(2).all(|p| p[1] > p[0]));
    assert!(
        a.iter()
            .chain(&b)
            .all(|angle| both.iter().any(|x| (angle - x).abs() < 1e-10))
    );
    let coarse = Dubins3p::fit_sampled_with_count(start, middle, end, 1., 36).unwrap();
    let fine = Dubins3p::fit_sampled_with_count(start, middle, end, 1., 360).unwrap();
    assert_eq!(fine, Dubins3p::fit_sampled(start, middle, end, 1.).unwrap());
    assert!(fine.length() <= coarse.length() + 1e-12);
    assert_eq!(
        Dubins3p::fit_sampled_with_count(start, middle, end, 1., 0),
        Err(Error::InvalidSampleCount)
    );
    let p = Dubins3p::fit_ellipse(start, middle, end, 1.).unwrap();
    verify(
        &p.legs()[0],
        start,
        Pose {
            position: middle,
            heading: p.middle_heading(),
        },
        1.,
    );
    verify(
        &p.legs()[1],
        Pose {
            position: middle,
            heading: p.middle_heading(),
        },
        end,
        1.,
    );
}

#[test]
fn ellipse_and_ranges_are_scale_invariant() {
    use clothoid::{Dubins3p, Point};
    let start = Pose::new(0.1, -0.2, 0.4);
    let middle = Point::new(1., 1.);
    let end = Pose::new(3., 0.5, -0.7);
    let reference = Dubins3p::fit_ellipse(start, middle, end, 1.).unwrap();
    let angles = Dubins3p::range_angles(start, middle, end, 1.).unwrap();
    for scale in [1e-80, 1e80] {
        let point = |p: Point| Point::new(p.x * scale, p.y * scale);
        let pose = |p: Pose| Pose {
            position: point(p.position),
            heading: p.heading,
        };
        let candidate =
            Dubins3p::fit_ellipse(pose(start), point(middle), pose(end), 1. / scale).unwrap();
        close(candidate.length() / scale, reference.length(), 1e-10);
        close(
            (candidate.middle_heading() - reference.middle_heading()).sin(),
            0.,
            1e-10,
        );
        let scaled =
            Dubins3p::range_angles(pose(start), point(middle), pose(end), 1. / scale).unwrap();
        assert_eq!(scaled.len(), angles.len());
        for (a, b) in scaled.iter().zip(&angles) {
            close(*a, *b, 1e-10);
        }
    }
}
