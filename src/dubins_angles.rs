//! Upstream Dubins range-angle and three-point ellipse candidate equations.
//! Adapted from Dubins.cc and Dubins3p_ellipse.cc (Copyright (c) 2017
//! Enrico Bertolazzi, BSD-2-Clause; see LICENSE-UPSTREAM).
//! Roots are isolated on two bounded half-angle charts.

use crate::{Error, Point, Pose, fit::relative_angle};
use std::f64::consts::{PI, TAU};

// Ascending polynomial coefficients. Recursively partition [-1,1] at
// derivative roots, which also detects even-multiplicity tangencies.
fn unit_roots(coefficients: &[f64]) -> Vec<f64> {
    let mut c = coefficients;
    while c.len() > 1 && c[c.len() - 1] == 0. {
        c = &c[..c.len() - 1];
    }
    if c.len() <= 1 {
        return Vec::new();
    }
    let scale = c.iter().fold(0.0_f64, |s, x| s.max(x.abs()));
    if scale == 0. || !scale.is_finite() {
        return Vec::new();
    }
    let c: Vec<_> = c.iter().map(|x| x / scale).collect();
    if c.len() == 2 {
        let root = -c[0] / c[1];
        return if (-1. - 8. * f64::EPSILON..=1. + 8. * f64::EPSILON).contains(&root) {
            vec![root.clamp(-1., 1.)]
        } else {
            Vec::new()
        };
    }
    let derivative: Vec<_> = c
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, x)| i as f64 * x)
        .collect();
    let mut cuts = vec![-1.];
    cuts.extend(
        unit_roots(&derivative)
            .into_iter()
            .filter(|x| *x > -1. && *x < 1.),
    );
    cuts.push(1.);
    let eval = |x: f64| c.iter().rev().fold(0.0_f64, |v, a| v.mul_add(x, *a));
    let tolerance = 32. * f64::EPSILON * c.iter().map(|x| x.abs()).sum::<f64>();
    let mut roots = Vec::new();
    for &x in &cuts {
        if eval(x).abs() <= tolerance {
            roots.push(x);
        }
    }
    for pair in cuts.windows(2) {
        let (mut a, mut b) = (pair[0], pair[1]);
        let mut fa = eval(a);
        let fb = eval(b);
        if fa == 0. || fb == 0. || fa.signum() == fb.signum() {
            continue;
        }
        for _ in 0..64 {
            let m = a + 0.5 * (b - a);
            if m == a || m == b {
                break;
            }
            let fm = eval(m);
            if fm == 0. {
                a = m;
                b = m;
                break;
            }
            if fm.signum() == fa.signum() {
                a = m;
                fa = fm;
            } else {
                b = m;
            }
        }
        roots.push(a + 0.5 * (b - a));
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    roots
}

fn angle_roots(coefficients: &[f64]) -> Vec<f64> {
    let mut angles: Vec<_> = unit_roots(coefficients)
        .into_iter()
        .map(|x| 2. * x.atan())
        .collect();
    // cot(theta/2) chart covers large tan roots and theta=pi.
    let reciprocal: Vec<_> = coefficients.iter().rev().copied().collect();
    angles.extend(
        unit_roots(&reciprocal)
            .into_iter()
            .map(|x| 2. * 1.0_f64.atan2(x)),
    );
    normalize(&mut angles);
    angles
}

pub(crate) fn normalize(angles: &mut Vec<f64>) {
    for a in angles.iter_mut() {
        *a = a.rem_euclid(TAU);
        if *a >= TAU {
            *a = 0.;
        }
    }
    angles.sort_by(f64::total_cmp);
    angles.dedup_by(|a, b| (*a - *b).abs() < 1e-11);
    if angles.len() > 1 && angles[0] + TAU - angles[angles.len() - 1] < 1e-11 {
        angles.pop();
    }
}

// Same half-angle equations as get_range_angles_end. For fixed end
// heading, reverse the traversal, then add pi to the resulting angles.
pub(crate) fn range_angles_end(start: Pose, end: Point, k: f64) -> Result<Vec<f64>, Error> {
    let dx = end.x - start.position.x;
    let dy = end.y - start.position.y;
    let dir = dy.atan2(dx);
    let d = k * dx.hypot(dy);
    if !d.is_finite() {
        return Err(Error::NumericalRange);
    }
    // Outside this range neither CCC nor opposite-turn tangencies can
    // be active. Avoid overflowing the fourth-power polynomial.
    if d > 8. {
        return Ok(Vec::new());
    }
    let alpha = relative_angle(start.heading, dir);
    let (sa, ca) = alpha.sin_cos();
    let (s2, c2) = (2. * alpha).sin_cos();
    let d2 = d * d;
    let v = (10. - d2) * d2 - 2. * c2 * (1. - d2) + 26.;
    let w = (24. * d2 - 48.) * sa;
    let mut angles = Vec::new();
    for sd in [d, -d] {
        let t = sd * (c2 - d2);
        let a = 24. * (sd * sa + ca) + v - 4. * ((d2 * sa + s2) * sd + d2 * ca);
        let b = -8. * (t - s2) + w + sd * (16. * ca - 40.);
        let c = -2. * d2 * d2 + (-8. * d2 + 16.) * sa * sd + 12. * c2 + 4. * d2 * (c2 + 1.) + 52.;
        let e = 24. * (sd * sa - ca) + v - 4. * ((d2 * sa - s2) * sd - d2 * ca);
        let dd = -8. * (t + s2) + w + sd * (-16. * ca - 40.);
        angles.extend(angle_roots(&[e, dd, c, b, a]).into_iter().map(|x| x + dir));
        let tmp = sd * sa + d2 / 2. - 1.;
        angles.extend(
            angle_roots(&[tmp + ca, 2. * (sd + sa), tmp - ca])
                .into_iter()
                .map(|x| x + dir),
        );
    }
    normalize(&mut angles);
    Ok(angles)
}

pub(crate) fn range_angles_begin(start: Point, end: Pose, k: f64) -> Result<Vec<f64>, Error> {
    let reverse = Pose {
        position: end.position,
        heading: relative_angle(end.heading, 0.) + PI,
    };
    let mut angles = range_angles_end(reverse, start, k)?;
    for angle in &mut angles {
        *angle += PI;
    }
    normalize(&mut angles);
    Ok(angles)
}

// Ellipse geometric construction, in the normalized chord frame. The
// four pairs of endpoint turning centers generate candidate headings.
pub(crate) fn ellipse_headings(
    start: Pose,
    middle: Point,
    end: Pose,
    k: f64,
) -> Result<Vec<f64>, Error> {
    let (si, ci) = start.heading.sin_cos();
    let (sf, cf) = end.heading.sin_cos();
    let dx = (end.position.x - start.position.x) * k;
    let dy = (end.position.y - start.position.y) * k;
    let mx = (middle.x - start.position.x) * k;
    let my = (middle.y - start.position.y) * k;
    if [dx, dy, mx, my].iter().any(|x| !x.is_finite()) {
        return Err(Error::NumericalRange);
    }
    let mut headings = Vec::new();
    for i in [1., -1.] {
        for j in [1., -1.] {
            let x = dx + j * sf - i * si;
            let y = dy - j * cf + i * ci;
            let l = x.hypot(y);
            if l == 0. || !l.is_finite() {
                continue;
            }
            let (ux, uy) = (x / l, y / l);
            let (px, py) = (mx - i * si, my + i * ci);
            let x0 = 2. * (px * ux + py * uy) / l - 1.;
            let y0 = 2. * (py * ux - px * uy) / l;
            let r = 2. / l;
            let c = [
                -x0 * (r + y0),
                -2. * r * y0 + 2. * x0 * x0 - 2. * y0 * y0 - 2.,
                6. * x0 * y0,
                -2. * r * y0 - 2. * x0 * x0 + 2. * y0 * y0 + 2.,
                x0 * (r - y0),
            ];
            if c.iter().any(|v| !v.is_finite()) {
                continue;
            }
            for theta in angle_roots(&c) {
                let (s, c) = theta.sin_cos();
                let a = -(r * c + y0) * s / (s * y0 + c * x0);
                if a < 0. {
                    continue;
                }
                headings.push(theta + y.atan2(x));
            }
        }
    }
    normalize(&mut headings);
    Ok(headings)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn half_angle_roots_cover_tangency_and_pi() {
        let roots = unit_roots(&[0.25, -1., 1.]);
        assert_eq!(roots, vec![0.5]);
        let angles = angle_roots(&[1., 0., 0.]);
        assert_eq!(angles, vec![PI]);
        let angles = angle_roots(&[-4., 0., 1.]);
        assert_eq!(angles.len(), 2);
        assert!((angles[0] - 2. * 2.0_f64.atan()).abs() < 1e-12);
    }
}
