use clothoid::{Clothoid, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "expected {expected:.16e}, got {actual:.16e} (tolerance {tolerance:e})"
    );
}

fn point_close(actual: Point, expected: Point, tolerance: f64) {
    close(actual.x, expected.x, tolerance);
    close(actual.y, expected.y, tolerance);
}

#[test]
fn straight_line_with_nonzero_origin_and_heading() {
    let curve = Clothoid::segment(Pose::new(2.0, -3.0, FRAC_PI_2), 5.0).unwrap();
    point_close(
        curve.end().unwrap().pose.position,
        Point::new(2.0, 2.0),
        1e-14,
    );
    let mid = curve.sample(2.0).unwrap();
    close(mid.curvature, 0.0, 0.0);
    point_close(mid.tangent(), Point::new(0.0, 1.0), 1e-15);
    point_close(mid.normal(), Point::new(-1.0, 0.0), 1e-15);
}

#[test]
fn positive_and_negative_circular_arcs() {
    for sign in [-1.0, 1.0] {
        let curve = Clothoid::circle_arc(Pose::default(), sign * 0.5, PI).unwrap();
        let end = curve.end().unwrap();
        point_close(end.pose.position, Point::new(2.0, sign * 2.0), 1e-14);
        close(end.pose.heading, sign * FRAC_PI_2, 1e-15);
        close(end.curvature, sign * 0.5, 0.0);
    }
}

#[test]
fn near_zero_curvature_preserves_small_lateral_displacement() {
    let arc = Clothoid::circle_arc(Pose::default(), 1e-12, 2.0).unwrap();
    point_close(
        arc.end().unwrap().pose.position,
        Point::new(2.0, 2e-12),
        1e-24,
    );
}

#[test]
fn fresnel_reference_values() {
    // Standard mathematical Fresnel integrals:
    // C(s) = integral cos(pi*t²/2) dt; S(s) = integral sin(pi*t²/2) dt.
    let curve = Clothoid::new(Pose::default(), 0.0, PI, 2.0).unwrap();
    point_close(
        curve.position_at(1.0).unwrap(),
        Point::new(0.779_893_400_376_822_8, 0.438_259_147_390_354_8),
        2e-15,
    );
    point_close(
        curve.end().unwrap().pose.position,
        Point::new(0.488_253_406_075_340_73, 0.343_415_678_363_698_24),
        2e-15,
    );
}

#[test]
fn highly_oscillatory_clothoid_with_stationary_point() {
    // Independent high-precision reference, also in the Fresnel fixture.
    let curve = Clothoid::new(Pose::new(0.0, 0.0, 0.2), -1e12, 2e12, 1.0).unwrap();
    point_close(
        curve.end().unwrap().pose.position,
        Point::new(7.243_420_447_970_857e-7, 1.617_688_316_572_187_4e-6),
        1e-19,
    );
}

#[test]
fn evaluation_is_consistent_with_arc_length_and_derivatives() {
    let curve = Clothoid::new(Pose::new(1.0, -2.0, 0.3), -0.4, 0.2, 7.0).unwrap();
    let s = 3.0;
    let h = 1e-5;
    let plus = curve.position_at(s + h).unwrap();
    let minus = curve.position_at(s - h).unwrap();
    let sample = curve.sample(s).unwrap();
    point_close(
        Point::new(
            (plus.x - minus.x) / (2.0 * h),
            (plus.y - minus.y) / (2.0 * h),
        ),
        sample.tangent(),
        1e-9,
    );
    close(sample.curvature, 0.2, 1e-15);
    close(sample.pose.heading, 0.0, 1e-15);
}

#[test]
fn continuity_at_the_circular_arc_limit() {
    let start = Pose::new(0.2, 0.3, -0.4);
    let circular = Clothoid::circle_arc(start, 0.5, 4.0).unwrap();
    let nearly_circular = Clothoid::new(start, 0.5, 1e-13, 4.0).unwrap();
    point_close(
        circular.end().unwrap().pose.position,
        nearly_circular.end().unwrap().pose.position,
        2e-12,
    );
}

#[test]
fn reversed_curve_preserves_geometry() {
    let curve = Clothoid::new(Pose::new(1.0, 2.0, 0.4), -0.2, 0.15, 8.0).unwrap();
    let reverse = curve.reversed().unwrap();
    assert_eq!(curve.length(), reverse.length());
    assert_eq!(curve.curvature_rate(), reverse.curvature_rate());
    for i in 0..=16 {
        let s = i as f64 * curve.length() / 16.0;
        let forward = curve.sample(s).unwrap();
        let backward = reverse.sample(curve.length() - s).unwrap();
        point_close(forward.pose.position, backward.pose.position, 1e-12);
        close(forward.curvature, -backward.curvature, 1e-14);
        let t = backward.tangent();
        point_close(forward.tangent(), Point::new(-t.x, -t.y), 1e-14);
    }
}

#[test]
fn invalid_inputs_and_boundary_cases() {
    assert_eq!(
        Clothoid::segment(Pose::default(), -1.0),
        Err(Error::NegativeLength)
    );
    assert_eq!(
        Clothoid::segment(Pose::new(0.0, f64::NAN, 0.0), 1.0),
        Err(Error::NonFiniteInput)
    );
    let point = Clothoid::new(Pose::new(1.0, 2.0, 3.0), 4.0, 5.0, 0.0).unwrap();
    assert_eq!(point.end().unwrap().pose, point.start());
    assert_eq!(point.position_at(1.0), Err(Error::ParameterOutOfRange));
    assert_eq!(point.heading_at(-1.0), Err(Error::ParameterOutOfRange));
    assert_eq!(
        point.curvature_at(f64::INFINITY),
        Err(Error::NonFiniteInput)
    );

    let oscillatory = Clothoid::new(Pose::default(), 1.0, 1e18, 1.0).unwrap();
    assert_eq!(oscillatory.end(), Err(Error::NumericalRange));
    let full_circle = Clothoid::circle_arc(Pose::default(), 1.0, TAU).unwrap();
    point_close(
        full_circle.end().unwrap().pose.position,
        Point::default(),
        1e-14,
    );
}
