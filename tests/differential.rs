use clothoid::{Clothoid, CompositeCurve, Continuity, Error, Point, Pose};

fn close(a: f64, b: f64, tol: f64) {
    assert!(
        (a - b).abs() <= tol * (1. + a.abs().max(b.abs())),
        "{a:e} != {b:e}"
    );
}
fn point(a: Point, b: Point, tol: f64) {
    close(a.x, b.x, tol);
    close(a.y, b.y, tol);
}
fn difference(a: Point, b: Point, h: f64) -> Point {
    Point::new((a.x - b.x) / (2. * h), (a.y - b.y) / (2. * h))
}

#[test]
fn base_and_iso_analytic_derivatives() {
    let c = Clothoid::new(Pose::new(0.4, -0.2, 0.3), -0.4, 0.45, 4.).unwrap();
    for s in [0.2, 1.4, 3.7] {
        let h = 1e-5;
        let state = c.derivatives_at(s).unwrap();
        let plus = c.derivatives_at(s + h).unwrap();
        let minus = c.derivatives_at(s - h).unwrap();
        point(
            state.position_derivatives[0],
            difference(plus.sample.pose.position, minus.sample.pose.position, h),
            1e-9,
        );
        for i in 1..4 {
            point(
                state.position_derivatives[i],
                difference(
                    plus.position_derivatives[i - 1],
                    minus.position_derivatives[i - 1],
                    h,
                ),
                1e-9,
            );
        }
        for (d, n) in state
            .tangent_derivatives()
            .into_iter()
            .zip(state.normal_derivatives())
        {
            assert_eq!(n, Point::new(-d.y, d.x));
        }
        for offset in [-0.4, 0., 1.] {
            let x = c.offset_derivatives_at(s, offset).unwrap();
            let a = c.offset_derivatives_at(s + h, offset).unwrap();
            let b = c.offset_derivatives_at(s - h, offset).unwrap();
            point(
                x.derivatives[0],
                difference(a.position, b.position, h),
                1e-9,
            );
            for i in 1..3 {
                point(
                    x.derivatives[i],
                    difference(a.derivatives[i - 1], b.derivatives[i - 1], h),
                    1e-9,
                );
            }
        }
    }
    let singular = Clothoid::new(Pose::default(), 0., 1., 2.).unwrap();
    let d = singular.offset_derivatives_at(1., 1.).unwrap();
    assert_eq!(d.derivatives[0], Point::default());
    close(d.derivatives[1].x, -0.5_f64.cos(), 1e-14);
    close(d.derivatives[1].y, -0.5_f64.sin(), 1e-14);
    let (a, b) = c.split_at(2.).unwrap();
    let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();
    let a = list.derivatives_at(3.).unwrap().position_derivatives;
    let b = c.derivatives_at(3.).unwrap().position_derivatives;
    for (a, b) in a.into_iter().zip(b) {
        point(a, b, 1e-12);
    }
    assert_eq!(c.derivatives_at(-1.), Err(Error::ParameterOutOfRange));
}

#[test]
fn curvature_extrema_variation_and_energy() {
    let c = Clothoid::new(Pose::new(0., 0., 0.3), -1., 1., 3.).unwrap();
    assert_eq!(c.curvature_range().unwrap(), [-1., 2.]);
    assert_eq!(c.heading_change_range().unwrap(), [-0.5, 1.5]);
    close(c.heading_total_variation().unwrap(), 2.5, 1e-14);
    close(c.curvature_total_variation().unwrap(), 3., 1e-14);
    close(c.integral_curvature2().unwrap(), 3., 1e-14);
    let expected = [
        c.integral_curvature2().unwrap(),
        c.integral_jerk2().unwrap(),
        c.integral_snap2().unwrap(),
    ];
    let mut integral = [0.; 3];
    // Simpson quadrature of the norms of independently evaluated
    // position derivatives, exact for the quadratic and quartic terms.
    let n = 2000;
    for i in 0..=n {
        let s = c.length() * i as f64 / n as f64;
        let d = c.derivatives_at(s).unwrap();
        let w = if i == 0 || i == n {
            1.
        } else if i % 2 == 0 {
            2.
        } else {
            4.
        };
        for (j, p) in d.position_derivatives[1..].iter().enumerate() {
            integral[j] += w * (p.x * p.x + p.y * p.y);
        }
    }
    for (a, b) in expected.into_iter().zip(integral) {
        close(a, b * c.length() / (3. * n as f64), 1e-10);
    }
    let line = Clothoid::segment(Pose::default(), 3.).unwrap();
    assert_eq!(line.integral_snap2().unwrap(), 0.);
    let circle = Clothoid::circle_arc(Pose::default(), 2., 3.).unwrap();
    assert_eq!(circle.integral_curvature2().unwrap(), 12.);
    assert_eq!(circle.integral_jerk2().unwrap(), 48.);
    assert_eq!(circle.integral_snap2().unwrap(), 192.);
}

#[test]
fn g1_heading_sensitivities_match_finite_differences() {
    let h = 1e-5;
    for (a, b) in [
        (Pose::default(), Pose::new(2., 0., 0.)),
        (Pose::new(0., 0., 0.3), Pose::new(2., 1., 0.9)),
        (Pose::new(0.2, -0.3, -1.5), Pose::new(1.1, 2., 1.3)),
        (Pose::new(0., 0., 2.5), Pose::new(3., 0., 2.8)),
    ] {
        let fit = Clothoid::fit_g1_with_derivatives(a, b).unwrap();
        let fields = |f: &clothoid::G1FitDerivatives| {
            [
                f.length,
                f.initial_curvature,
                f.curvature_rate,
                f.phase_quadratic,
                f.phase_linear,
            ]
        };
        let values = |c: &Clothoid| {
            [
                c.length(),
                c.initial_curvature(),
                c.curvature_rate(),
                c.curvature_rate() * c.length() * c.length(),
                c.initial_curvature() * c.length(),
            ]
        };
        for i in 0..2 {
            let eval = |delta| {
                let (mut start, mut end) = (a, b);
                if i == 0 {
                    start.heading += delta;
                } else {
                    end.heading += delta;
                }
                Clothoid::fit_g1_with_derivatives(start, end).unwrap()
            };
            let (plus, minus) = (eval(h), eval(-h));
            let (vplus, vminus) = (values(&plus.curve), values(&minus.curve));
            for (j, derivative) in fields(&fit).into_iter().enumerate() {
                close(
                    derivative.gradient[i],
                    (vplus[j] - vminus[j]) / (2. * h),
                    1e-7,
                );
                for axis in 0..2 {
                    close(
                        derivative.hessian[axis][i],
                        (fields(&plus)[j].gradient[axis] - fields(&minus)[j].gradient[axis])
                            / (2. * h),
                        1e-6,
                    );
                    close(
                        derivative.hessian[axis][i],
                        derivative.hessian[i][axis],
                        1e-12,
                    );
                }
            }
        }
    }
}
