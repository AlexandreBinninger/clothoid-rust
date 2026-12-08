use clothoid::{
    Error,
    fresnel::{generalized, generalized_moments},
};

#[test]
fn high_precision_reference_grid() {
    let mut worst: f64 = 0.0;
    let mut worst_relative: f64 = 0.0;
    let mut count = 0;
    for line in include_str!("data/fresnel.csv").lines().skip(1) {
        let fields: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
        let (a, b, c) = (fields[0], fields[1], fields[2]);
        let values = generalized_moments(a, b, c).unwrap();
        let fast = generalized(a, b, c).unwrap();
        for (k, actual) in values.iter().enumerate() {
            let (re, im) = (fields[3 + 2 * k], fields[4 + 2 * k]);
            let error = (actual.cos - re).hypot(actual.sin - im);
            let magnitude = re.hypot(im);
            worst = worst.max(error);
            if magnitude > 1e-14 {
                worst_relative = worst_relative.max(error / magnitude);
            }
            // Tight absolute tolerance; relative tolerance also matters
            // for small, rapidly oscillating integrals.
            assert!(
                error <= 2e-14 && error <= 2e-15 + 2e-12 * magnitude,
                "moment {k} ({a:e}, {b:e}, {c:e}): {actual:?} expected ({re:e}, {im:e}), error {error:e}"
            );
        }
        let fast_error = (fast.cos - fields[3]).hypot(fast.sin - fields[4]);
        let magnitude = fields[3].hypot(fields[4]);
        assert!(
            fast_error <= 2e-14 && fast_error <= 2e-15 + 2e-12 * magnitude,
            "position-only integral ({a:e}, {b:e}, {c:e}): error {fast_error:e}"
        );
        worst = worst.max(fast_error);
        count += 1;
    }
    assert!(count >= 350, "incomplete reference fixture");
    println!(
        "{count} cases: max absolute error {worst:e}, max relative error for magnitude > 1e-14: {worst_relative:e}"
    );
}

#[test]
fn moment_derivatives() {
    let a = 7.25;
    let b = -2.3;
    let c = 0.4;
    let h = 1e-5;
    let m = generalized_moments(a, b, c).unwrap();
    let plus_a = generalized(a + h, b, c).unwrap();
    let minus_a = generalized(a - h, b, c).unwrap();
    let plus_b = generalized(a, b + h, c).unwrap();
    let minus_b = generalized(a, b - h, c).unwrap();
    assert!(((plus_a.cos - minus_a.cos) / (2.0 * h) + 0.5 * m[2].sin).abs() < 1e-10);
    assert!(((plus_a.sin - minus_a.sin) / (2.0 * h) - 0.5 * m[2].cos).abs() < 1e-10);
    assert!(((plus_b.cos - minus_b.cos) / (2.0 * h) + m[1].sin).abs() < 1e-10);
    assert!(((plus_b.sin - minus_b.sin) / (2.0 * h) - m[1].cos).abs() < 1e-10);
}

#[test]
fn input_validation() {
    assert_eq!(generalized(f64::NAN, 0.0, 0.0), Err(Error::NonFiniteInput));
    assert_eq!(
        generalized(0.0, f64::INFINITY, 0.0),
        Err(Error::NonFiniteInput)
    );
    assert_eq!(generalized(0.0, 0.0, f64::NAN), Err(Error::NonFiniteInput));
    assert_eq!(generalized(2e16, 0.0, 0.0), Err(Error::NumericalRange));
    assert_eq!(
        generalized_moments(0.0, -1e16, 0.0),
        Err(Error::NumericalRange)
    );
}

#[test]
fn high_precision_fast_path_and_interval_boundaries() {
    let mut worst = 0.0_f64;
    let mut count = 0;
    for row in include_str!("data/fresnel_fast.csv").lines().skip(1) {
        let a: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
        let v = generalized(a[0], a[1], a[2]).unwrap();
        let err = (v.cos - a[3]).hypot(v.sin - a[4]);
        worst = worst.max(err);
        assert!(
            err <= 2e-14 && err <= 2e-15 + 2e-12 * a[3].hypot(a[4]),
            "{row}: {v:?}, {err:e}"
        );
        let moments = generalized_moments(a[0], a[1], a[2]).unwrap();
        for (k, v) in moments.iter().enumerate() {
            let (re, im) = (a[3 + 2 * k], a[4 + 2 * k]);
            let err = (v.cos - re).hypot(v.sin - im);
            worst = worst.max(err);
            assert!(
                err <= 2e-14 && err <= 2e-15 + 2e-12 * re.hypot(im),
                "moment {k} {row}: {v:?}, {err:e}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 934);
    println!("Fast Fresnel path: {count} independent cases; max absolute error {worst:e}");
}
