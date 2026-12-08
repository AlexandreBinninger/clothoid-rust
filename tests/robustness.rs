//! Scale invariance, finite domains and difficult phase regression tests.
use clothoid::{Clothoid, ClothoidSpline, CompositeCurve, Continuity, Error, Point, Pose, fit_g2};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e} (tol {tol:e})");
}
fn point_close(a: Point, b: Point, scale: f64, tol: f64) {
    close(a.x / scale, b.x, tol);
    close(a.y / scale, b.y, tol);
}
fn scaled_point(p: Point, scale: f64) -> Point {
    Point::new(p.x * scale, p.y * scale)
}

#[test]
fn extreme_scale_fitting_and_sampling() {
    let c = Clothoid::new(Pose::new(0.1, -0.3, 0.25), -0.2, 0.15, 3.).unwrap();
    for scale in [1e-140, 1e-70, 1e70, 1e140] {
        let a = c.scaled(scale, Point::default()).unwrap();
        let refit = Clothoid::fit_g1(a.start(), a.end().unwrap().pose).unwrap();
        let g2 = fit_g2(a.sample(0.).unwrap(), a.end().unwrap()).unwrap();
        close(refit.length() / scale, c.length(), 1e-10);
        close(g2.length() / scale, c.length(), 1e-10);
        for t in [0., 0.2, 1., 2., 3.] {
            let target = c.position_at(t).unwrap();
            point_close(a.position_at(t * scale).unwrap(), target, scale, 1e-12);
            point_close(
                refit.position_at(refit.length() * (t / 3.)).unwrap(),
                target,
                scale,
                1e-10,
            );
            // Evaluate at equivalent fractional parameter to account
            // for a tiny length difference in the fitted geometry.
            point_close(
                g2.sample(g2.length() * (t / 3.)).unwrap().pose.position,
                target,
                scale,
                1e-10,
            );
            assert!(
                a.bounding_box()
                    .unwrap()
                    .contains(a.position_at(t * scale).unwrap())
            );
        }
        let points: Vec<_> = [0., 0.5, 1.5, 2.5, 3.]
            .into_iter()
            .map(|s| a.position_at(s * scale).unwrap())
            .collect();
        let spline = ClothoidSpline::interpolate_with_curvatures(
            &points,
            a.initial_curvature(),
            a.end().unwrap().curvature,
        )
        .unwrap();
        close(spline.length() / scale, c.length(), 1e-9);
    }
}

#[test]
fn extreme_scale_geometry_queries() {
    let a = Clothoid::new(Pose::new(0., 0., 0.2), -0.1, 0.12, 4.).unwrap();
    let at = a.sample(2.).unwrap();
    let target = Point::new(
        at.pose.position.x + 0.2 * at.normal().x,
        at.pose.position.y + 0.2 * at.normal().y,
    );
    let cross = Clothoid::segment(
        Pose::new(
            at.pose.position.x - at.normal().x,
            at.pose.position.y - at.normal().y,
            at.pose.heading + std::f64::consts::FRAC_PI_2,
        ),
        2.,
    )
    .unwrap();
    for scale in [1e-140, 1e-70, 1e70, 1e140] {
        let c = a.scaled(scale, Point::default()).unwrap();
        let x = cross.scaled(scale, Point::default()).unwrap();
        let p = c
            .project_with_tolerance(scaled_point(target, scale), 1e-9 * scale)
            .unwrap();
        close(p.s / scale, 2., 1e-7);
        close(p.distance / scale, 0.2, 1e-10);
        let hits = c.intersections_with_tolerance(&x, 1e-9 * scale).unwrap();
        assert!(hits.iter().any(|h| (h.s / scale - 2.).abs() < 1e-8));
        let d = c.offset(0.3 * scale).unwrap();
        point_close(
            d.position_at(d.offset_parameter(2. * scale).unwrap())
                .unwrap(),
            a.offset_position_at(2., 0.3).unwrap(),
            scale,
            1e-11,
        );
        let (l, r) = c.split_at(scale).unwrap();
        let list = CompositeCurve::new([l, r], Continuity::G2).unwrap();
        let p = list
            .project_in_range(scaled_point(target, scale), scale, 3. * scale)
            .unwrap();
        close(p.projection.s / scale, 2., 1e-7);
    }
}

#[test]
fn subnormal_rate_keeps_representable_quadratic_phase() {
    let rate = f64::from_bits(1);
    let l = 1e161;
    let c = Clothoid::new(Pose::default(), 0., rate, l).unwrap();
    let q = ((rate * l) * l) * 0.5;
    assert!(q > 0.01);
    close(c.heading_at(l).unwrap(), q, 1e-16);
    let reference = Clothoid::new(Pose::default(), 0., 2. * q, 1.).unwrap();
    point_close(
        c.position_at(l).unwrap(),
        reference.position_at(1.).unwrap(),
        l,
        1e-14,
    );
    let tangent = c.derivatives_at(l).unwrap().position_derivatives[0];
    close(tangent.x, q.cos(), 1e-14);
    close(tangent.y, q.sin(), 1e-14);
}

#[test]
fn large_initial_heading_trim_and_reverse_preserve_locus() {
    let c = Clothoid::new(Pose::new(0.3, -0.2, 1e100), -0.4, 0.3, 4.).unwrap();
    let trimmed = c.trimmed(1., 3.).unwrap();
    let reversed = c.reversed().unwrap();
    let angle = 0.7_f64;
    let rotated = c.rotated(angle, Point::default()).unwrap();
    let (sin, cos) = angle.sin_cos();
    for i in 0..=16 {
        let f = i as f64 / 16.;
        point_close(
            trimmed.position_at(2. * f).unwrap(),
            c.position_at(1. + 2. * f).unwrap(),
            1.,
            1e-12,
        );
        point_close(
            reversed.position_at(4. * f).unwrap(),
            c.position_at(4. - 4. * f).unwrap(),
            1.,
            1e-12,
        );
        let p = c.position_at(4. * f).unwrap();
        point_close(
            rotated.position_at(4. * f).unwrap(),
            Point::new(cos * p.x - sin * p.y, sin * p.x + cos * p.y),
            1.,
            1e-12,
        );
    }
}

#[test]
fn invalid_scales_and_query_limits_report_errors() {
    let c = Clothoid::new(Pose::default(), 0.1, 0.2, 2.).unwrap();
    assert_eq!(
        c.scaled(f64::MAX, Point::default()),
        Err(Error::NumericalRange)
    );
    assert_eq!(
        c.scaled(f64::from_bits(1), Point::default()),
        Err(Error::NumericalRange)
    );
    assert_eq!(
        c.adaptive_parameters(f64::MIN_POSITIVE, 1.),
        Err(Error::QueryLimit)
    );
}

#[test]
fn known_g2_sources_across_turn_and_curvature_grid() {
    let mut count = 0;
    for theta in [-2.4, 0., 1.8] {
        for k in [-0.5, 0., 0.5] {
            for dk in [-0.3, 0., 0.3] {
                for l in [1., 2.5] {
                    let c = Clothoid::new(Pose::new(0.2, -0.4, theta), k, dk, l).unwrap();
                    let target = c.end().unwrap();
                    let fitted = fit_g2(c.sample(0.).unwrap(), target).unwrap();
                    let end = fitted.end().unwrap();
                    point_close(end.pose.position, target.pose.position, 1., 1e-10 * l);
                    close((end.pose.heading - target.pose.heading).sin(), 0., 1e-10);
                    close(end.curvature, target.curvature, 1e-10 / l);
                    close(fitted.length(), l, 1e-9 * l);
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 54);
}
