use clothoid::{BoundingBox, Clothoid, CompositeCurve, Continuity, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} != {b:e} (tol {tol:e})");
}
fn point(a: Point, b: Point, tol: f64) {
    close(a.x, b.x, tol);
    close(a.y, b.y, tol);
}

#[test]
fn translation_rotation_and_scaling() {
    let c = Clothoid::new(Pose::new(1.0, -2.0, 0.4), -0.2, 0.15, 6.0).unwrap();
    let translated = c.translated(4.0, 3.0).unwrap();
    let center = Point::new(-1.0, 2.0);
    let rotated = c.rotated(FRAC_PI_2, center).unwrap();
    let scaled = c.scaled(2.5, center).unwrap();
    close(scaled.length(), 2.5 * c.length(), 1e-14);
    for i in 0..=20 {
        let s = c.length() * i as f64 / 20.0;
        let a = c.sample(s).unwrap();
        point(
            translated.position_at(s).unwrap(),
            Point::new(a.pose.position.x + 4., a.pose.position.y + 3.),
            1e-12,
        );
        point(
            rotated.position_at(s).unwrap(),
            Point::new(
                center.x - (a.pose.position.y - center.y),
                center.y + (a.pose.position.x - center.x),
            ),
            1e-12,
        );
        point(
            scaled.position_at(s * 2.5).unwrap(),
            Point::new(
                center.x + 2.5 * (a.pose.position.x - center.x),
                center.y + 2.5 * (a.pose.position.y - center.y),
            ),
            1e-12,
        );
        close(
            scaled.curvature_at(s * 2.5).unwrap(),
            a.curvature / 2.5,
            1e-14,
        );
    }
    close(scaled.curvature_rate(), c.curvature_rate() / 6.25, 1e-14);
    assert_eq!(c.scaled(0.0, center), Err(Error::InvalidScale));
    assert_eq!(c.scaled(-1.0, center), Err(Error::InvalidScale));
    assert_eq!(c.rotated(f64::NAN, center), Err(Error::NonFiniteInput));
}

#[test]
fn trim_split_and_composite_indexing() {
    let c = Clothoid::new(Pose::new(2., -1., 0.3), -0.3, 0.2, 5.).unwrap();
    let (a, b) = c.split_at(1.7).unwrap();
    assert_eq!(a.end().unwrap().pose, b.start());
    assert_eq!(a.end().unwrap().curvature, b.initial_curvature());
    let trimmed = c.trimmed(1.1, 4.7).unwrap();
    for i in 0..=20 {
        let s = trimmed.length() * i as f64 / 20.;
        point(
            trimmed.position_at(s).unwrap(),
            c.position_at(s + 1.1).unwrap(),
            1e-12,
        );
        close(
            trimmed.curvature_at(s).unwrap(),
            c.curvature_at(s + 1.1).unwrap(),
            1e-14,
        );
    }
    let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();
    let clipped = list.trimmed(0.6, 4.0).unwrap();
    assert_eq!(clipped.segments().len(), 2);
    for i in 0..=20 {
        let s = clipped.length() * i as f64 / 20.;
        point(
            clipped.sample(s).unwrap().pose.position,
            c.position_at(s + 0.6).unwrap(),
            1e-12,
        );
    }
    let (left, right) = list.split_at(1.7).unwrap();
    assert_eq!(left.segments().len(), 1);
    assert_eq!(right.segments().len(), 1);
    assert_eq!(c.trimmed(3., 1.), Err(Error::ParameterOutOfRange));
    assert_eq!(list.trimmed(1., 1.), Err(Error::EmptyCurve));
    assert_eq!(c.trimmed(2., 2.).unwrap().length(), 0.0);
}

#[test]
fn analytic_bounding_boxes() {
    let line = Clothoid::segment(Pose::new(1., 2., FRAC_PI_2), 4.).unwrap();
    let box_ = line.bounding_box().unwrap();
    point(box_.min(), Point::new(1., 2.), 1e-12);
    point(box_.max(), Point::new(1., 6.), 1e-12);
    let circle = Clothoid::circle_arc(Pose::default(), 0.5, 100. * TAU).unwrap();
    let box_ = circle.bounding_box().unwrap();
    point(box_.min(), Point::new(-2., 0.), 1e-11);
    point(box_.max(), Point::new(2., 4.), 1e-11);
    let arc = Clothoid::circle_arc(Pose::default(), -1., PI).unwrap();
    let box_ = arc.bounding_box().unwrap();
    point(box_.min(), Point::new(0., -2.), 1e-12);
    point(box_.max(), Point::new(1., 0.), 1e-12);
}

#[test]
fn bounding_boxes_contain_multi_turn_and_inflection_curves() {
    for (theta, k0, dk, l) in [
        (0.4, -2., 1., 10.),
        (-1.3, 4., -0.3, 20.),
        (2.2, 0., -7., 10.),
        (0.1, 3., 0.2, 30.),
        (0.3, 0., 2e8, 1.),
    ] {
        let c = Clothoid::new(Pose::new(2., 3., theta), k0, dk, l).unwrap();
        let b = c.bounding_box().unwrap();
        for i in 0..=2000 {
            let s = l * (i as f64 / 2000.);
            let p = c.position_at(s).unwrap();
            assert!(b.contains(p), "missing point {p:?} at {s}, bounds {b:?}");
        }
    }
}

#[test]
fn box_operations() {
    let a = BoundingBox::new(Point::new(0., 0.), Point::new(2., 3.)).unwrap();
    let b = BoundingBox::new(Point::new(2., 2.), Point::new(4., 5.)).unwrap();
    assert!(a.intersects(&b));
    let union = a.union(&b);
    assert_eq!(union.min(), Point::new(0., 0.));
    assert_eq!(union.max(), Point::new(4., 5.));
    close(a.distance_to_point(Point::new(5., 7.)).unwrap(), 5., 1e-14);
    assert!(a.expanded(1.).unwrap().contains(Point::new(-1., -1.)));
    assert_eq!(
        BoundingBox::new(Point::new(2., 0.), Point::new(1., 1.)),
        Err(Error::InvalidBounds)
    );
}

#[test]
fn oscillatory_inflection_rounding_envelope() {
    // At huge phase the stationary contribution is sensitive to rounding
    // of scaled Fresnel coefficients. Bounds must include those errors.
    for dk in [1e10_f64, 1e12, 1e15] {
        let c = Clothoid::new(Pose::new(0., 0., 0.3), -0.49999999999 * dk, dk, 1.).unwrap();
        let bounds = c.bounding_box().unwrap();
        for i in 0..=2000 {
            let s = 0.49999999999 + (i as f64 / 100. - 10.) / dk.sqrt();
            assert!(
                bounds.contains(c.position_at(s).unwrap()),
                "phase {dk:e}, s {s}"
            );
        }
    }
}

#[test]
fn spline_transforms_preserve_waypoints() {
    use clothoid::ClothoidSpline;
    let points = [Point::new(0., 0.), Point::new(1., 0.5), Point::new(3., 0.2)];
    let spline = ClothoidSpline::interpolate(&points).unwrap();
    let transformed = spline
        .scaled(2., Point::default())
        .unwrap()
        .translated(1., -1.)
        .unwrap();
    assert_eq!(transformed.method(), spline.method());
    close(transformed.length(), 2. * spline.length(), 1e-12);
    for (&s, p) in transformed.waypoint_parameters().iter().zip(points) {
        point(
            transformed.sample(s).unwrap().pose.position,
            Point::new(2. * p.x + 1., 2. * p.y - 1.),
            1e-10,
        );
    }
    let bounds = transformed.bounding_box().unwrap();
    assert!(bounds.contains(transformed.start().pose.position));
    assert!(bounds.contains(transformed.end().unwrap().pose.position));
}
