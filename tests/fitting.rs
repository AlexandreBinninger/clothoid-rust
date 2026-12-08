use clothoid::{Clothoid, Error, Pose};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn assert_fit(start: Pose, end: Pose) -> Clothoid {
    let fit = Clothoid::fit_g1(start, end).unwrap();
    let sample = fit.end().unwrap();
    let chord = (end.position.x - start.position.x).hypot(end.position.y - start.position.y);
    let error =
        (sample.pose.position.x - end.position.x).hypot(sample.pose.position.y - end.position.y);
    assert!(
        error < 1e-11 * chord,
        "position residual {error:e} for {start:?} -> {end:?}"
    );
    let angle_error = sample.pose.heading - end.heading;
    assert!(angle_error.sin().abs() < 1e-11 && angle_error.cos() > 0.0);
    assert_eq!(fit.start(), start);
    assert!(fit.length() >= chord * (1.0 - 1e-14));
    fit
}

#[test]
fn g1_straight_segment() {
    let fit = assert_fit(Pose::new(1.0, 2.0, 0.0), Pose::new(5.0, 2.0, 0.0));
    assert!((fit.length() - 4.0).abs() < 1e-14);
    assert_eq!(fit.initial_curvature(), 0.0);
    assert_eq!(fit.curvature_rate(), 0.0);
}

#[test]
fn g1_circular_arc() {
    let fit = assert_fit(Pose::default(), Pose::new(2.0, 2.0, FRAC_PI_2));
    assert!((fit.length() - PI).abs() < 1e-12);
    assert!((fit.initial_curvature() - 0.5).abs() < 1e-12);
    assert!(fit.curvature_rate().abs() < 1e-12);
}

#[test]
fn g1_varied_headings_and_chord_directions() {
    // Deterministic regression grid, including opposing endpoint headings.
    for i in -6..=6 {
        for j in -6..=6 {
            assert_fit(
                Pose::new(1.0, -3.0, 0.4 + i as f64 * 0.45),
                Pose::new(
                    1.0 + 4.0 * 0.4_f64.cos(),
                    -3.0 + 4.0 * 0.4_f64.sin(),
                    0.4 + j as f64 * 0.45,
                ),
            );
        }
    }
}

#[test]
fn g1_heading_periodicity_and_scaling() {
    let fit = assert_fit(Pose::new(0.0, 0.0, 0.2), Pose::new(2.0, 1.0, -0.5));
    let scaled = assert_fit(
        Pose::new(0.0, 0.0, 0.2 + TAU),
        Pose::new(20.0, 10.0, -0.5 - TAU),
    );
    assert!((scaled.length() / fit.length() - 10.0).abs() < 1e-11);
    assert!((scaled.initial_curvature() * 10.0 - fit.initial_curvature()).abs() < 1e-12);
    assert!((scaled.curvature_rate() * 100.0 - fit.curvature_rate()).abs() < 1e-12);
}

#[test]
fn g1_invalid_endpoints() {
    assert_eq!(
        Clothoid::fit_g1(Pose::default(), Pose::default()),
        Err(Error::CoincidentEndpoints)
    );
    assert_eq!(
        Clothoid::fit_g1(Pose::default(), Pose::new(1.0, 0.0, f64::NAN)),
        Err(Error::NonFiniteInput)
    );
}

#[test]
fn g1_rejects_unrepresentable_curvature_rate() {
    assert_eq!(
        Clothoid::fit_g1(Pose::default(), Pose::new(1e200, 0.0, 0.5)),
        Err(Error::NumericalRange)
    );
}

#[test]
fn g1_backward_heading_seam() {
    // ±π are identical tangent directions, not an instruction to make
    // a full revolution. Nearby cases should not generate huge loops.
    let start = Pose::new(0.0, 0.0, PI);
    let reference = assert_fit(start, Pose::new(1.0, 0.0, PI));
    for (a, b) in [
        (PI, -PI),
        (-PI, PI),
        (-PI, -PI),
        (PI - 1e-9, -PI + 1e-9),
        (-PI + 1e-9, PI - 1e-9),
        (PI + TAU, -PI - TAU),
    ] {
        let curve = assert_fit(Pose::new(0.0, 0.0, a), Pose::new(1.0, 0.0, b));
        assert!((curve.length() - reference.length()).abs() < 1e-7);
        assert!(curve.length() < 3.0);
        let turn = curve.end().unwrap().pose.heading - a;
        assert!(turn.abs() < 1e-7);
    }
}

#[test]
fn g1_full_angle_grid() {
    // Include all quadrants and both representations of the π seam.
    for i in 0..=64 {
        for j in 0..=64 {
            let a = PI * (i as f64 / 32.0 - 1.0);
            let b = PI * (j as f64 / 32.0 - 1.0);
            assert_fit(Pose::new(0.0, 0.0, a), Pose::new(1.0, 0.0, b));
        }
    }
}
