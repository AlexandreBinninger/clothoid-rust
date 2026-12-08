//! Search intervals from the point-clothoid projection algorithm of
//! Marco Frego and Enrico Bertolazzi (2019), DOI 10.1137/18M1200439.
//! Adapted from `ClothoidDistance.cc` at upstream revision dafdc29a.
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.

use crate::{
    Clothoid, Error, Point, fresnel,
    geometry::{linear_speed_inverse, reduced_heading},
    query::{diff, distance, dot},
};
use std::f64::consts::{PI, TAU};

/// A monotone-curvature piece, traversed from smaller to larger absolute
/// curvature (possibly opposite to the original curve).
#[derive(Clone, Copy)]
struct Span {
    start: f64,
    end: f64,
    k0: f64,
    k1: f64,
}

impl Span {
    fn length(self) -> f64 {
        (self.end - self.start).abs()
    }

    fn turn(self) -> f64 {
        (0.5 * self.k0 + 0.5 * self.k1) * self.length()
    }

    fn at_turn(self, angle: f64) -> f64 {
        let t = linear_speed_inverse(self.k0, self.k1, (angle / self.turn()).clamp(0., 1.));
        (self.end - self.start).mul_add(t, self.start)
    }

    fn split(self, s: f64, k: f64) -> (Self, Self) {
        (
            Self {
                end: s,
                k1: k,
                ..self
            },
            Self {
                start: s,
                k0: k,
                ..self
            },
        )
    }

    fn push(self, windows: &mut Vec<(f64, f64)>) {
        windows.push((self.start.min(self.end), self.start.max(self.end)));
    }
}

/// Restrict the search to at most one turn at a time using upstream's
/// standard-clothoid and quasi-circular cases. If a numerical reduction
/// is ill-conditioned, return None and let the general search handle it.
pub(crate) fn windows(curve: &Clothoid, q: Point) -> Result<Option<Vec<(f64, f64)>>, Error> {
    let l = curve.length();
    let dk = curve.curvature_rate();
    if dk == 0. {
        return Ok(None);
    }
    let k0 = curve.initial_curvature();
    let k1 = curve.curvature_at(l)?;
    let flex = -k0 / dk;
    let spans = if flex > 0. && flex < l {
        vec![
            Span {
                start: flex,
                end: 0.,
                k0: 0.,
                k1: k0.abs(),
            },
            Span {
                start: flex,
                end: l,
                k0: 0.,
                k1: k1.abs(),
            },
        ]
    } else if k0.abs() <= k1.abs() {
        vec![Span {
            start: 0.,
            end: l,
            k0: k0.abs(),
            k1: k1.abs(),
        }]
    } else {
        vec![Span {
            start: l,
            end: 0.,
            k0: k1.abs(),
            k1: k0.abs(),
        }]
    };
    let mut result = Vec::new();
    // Four turns measured from the inflection: upstream's transition to
    // the quasi-circular algorithm.
    let threshold = dk.abs().sqrt() * (4. * TAU).sqrt();
    if !threshold.is_finite() || threshold == 0. {
        return Ok(None);
    }
    for span in spans {
        if !span.turn().is_finite() {
            return Ok(None);
        }
        if span.turn() <= TAU {
            span.push(&mut result);
            continue;
        }
        if span.k0 >= threshold {
            if !quasi_circular(curve, q, span, &mut result)? {
                return Ok(None);
            }
        } else if span.k1 <= threshold {
            if !standard(curve, q, span, &mut result)? {
                return Ok(None);
            }
        } else {
            let h = (threshold - span.k0) / dk.abs();
            let s = span.start + (span.end - span.start).signum() * h;
            if s <= span.start.min(span.end) || s >= span.start.max(span.end) {
                return Ok(None);
            }
            let (first, second) = span.split(s, threshold);
            if !standard(curve, q, first, &mut result)?
                || !quasi_circular(curve, q, second, &mut result)?
            {
                return Ok(None);
            }
        }
    }
    if result
        .iter()
        .any(|&(a, b)| a >= b || !a.is_finite() || !b.is_finite())
    {
        return Ok(None);
    }
    Ok(Some(result))
}

// Distance from the query to the osculating-circle center, multiplied
// by absolute curvature. Avoid explicitly forming a possibly huge center.
fn circle_ratio(curve: &Clothoid, q: Point, s: f64) -> Result<f64, Error> {
    let p = curve.position_at(s)?;
    let k = curve.curvature_at(s)?;
    let (sin, cos) = reduced_heading(curve, s)?.sin_cos();
    let d = diff(q, p);
    Ok(k.mul_add(d.x, sin).hypot(k.mul_add(d.y, -cos)))
}

fn quasi_circular(
    curve: &Clothoid,
    q: Point,
    span: Span,
    windows: &mut Vec<(f64, f64)>,
) -> Result<bool, Error> {
    let mut stack = vec![span];
    let mut count = 0;
    while let Some(piece) = stack.pop() {
        count += 1;
        if count > 256 {
            return Ok(false);
        }
        if piece.turn() <= TAU {
            piece.push(windows);
        } else if circle_ratio(curve, q, piece.start)? >= 1. + 64. * f64::EPSILON {
            let end = piece.at_turn(TAU);
            Span { end, ..piece }.push(windows);
        } else if circle_ratio(curve, q, piece.end)? <= 1. - 64. * f64::EPSILON {
            let start = piece.at_turn(piece.turn() - TAU);
            Span { start, ..piece }.push(windows);
        } else {
            let s = piece.at_turn(0.5 * piece.turn());
            if s == piece.start || s == piece.end {
                return Ok(false);
            }
            let (left, right) = piece.split(s, curve.curvature_at(s)?.abs());
            stack.extend([right, left]);
        }
    }
    Ok(true)
}

fn standard_point(s: f64) -> Result<Point, Error> {
    let f = fresnel::generalized((PI * s) * s, 0., 0.)?;
    Ok(Point::new(s * f.cos, s * f.sin))
}

// In canonical Fresnel coordinates the spiral approaches (1/2,1/2).
// Its radius about that point decreases monotonically. The closest
// point lies within one turn on either side of the matching radius.
fn standard(
    curve: &Clothoid,
    q: Point,
    span: Span,
    windows: &mut Vec<(f64, f64)>,
) -> Result<bool, Error> {
    if span.turn() <= TAU {
        span.push(windows);
        return Ok(true);
    }
    let gamma = curve.curvature_rate().abs().sqrt() / PI.sqrt();
    let a = (span.k0 / gamma) / PI;
    let b = span.length().mul_add(gamma, a);
    if !a.is_finite() || !b.is_finite() || b <= a {
        return Ok(false);
    }
    let heading = reduced_heading(curve, span.start)? + if span.end < span.start { PI } else { 0. };
    let sign = curve.curvature_rate().signum();
    let (sin, cos) = (heading - sign * 0.5 * PI * a * a).sin_cos();
    let d = diff(q, curve.position_at(span.start)?);
    let pa = standard_point(a)?;
    let qb = Point::new(
        pa.x + gamma * (cos * d.x + sin * d.y),
        pa.y + gamma * sign * (-sin * d.x + cos * d.y),
    );
    let center = Point::new(0.5, 0.5);
    let target = distance(qb, center);
    let da = distance(pa, center);
    let db = distance(standard_point(b)?, center);
    if !target.is_finite() || da <= db {
        return Ok(false);
    }
    // Halley iteration for the matching radius, as in upstream. Keep
    // a bracket and bisect if an update would leave it.
    let s = if target >= da {
        a
    } else if target <= db {
        b
    } else {
        let mut lo = a;
        let mut hi = b;
        let mut s = 0.5 * (lo + hi);
        let mut converged = false;
        for _ in 0..48 {
            let radial = diff(standard_point(s)?, center);
            let rho = radial.x.hypot(radial.y);
            let f = rho - target;
            if f > 0. {
                lo = s;
            } else {
                hi = s;
            }
            if f.abs() <= 8. * f64::EPSILON * rho || hi - lo <= 8. * f64::EPSILON * b {
                converged = true;
                break;
            }
            let (sin, cos) = (0.5 * PI * s * s).sin_cos();
            let unit = Point::new(radial.x / rho, radial.y / rho);
            let df = dot(unit, Point::new(cos, sin));
            let transverse = dot(unit, Point::new(-sin, cos));
            let ddf = PI * s * transverse + transverse * transverse / rho;
            let step = f * df / (df * df - 0.5 * f * ddf);
            let next = s - step;
            s = if next > lo && next < hi {
                next
            } else {
                0.5 * (lo + hi)
            };
        }
        if !converged {
            return Ok(false);
        }
        s
    };
    let lower = (s.mul_add(s, -4.).max(0.).sqrt()).max(a);
    let upper = s.mul_add(s, 4.).sqrt().min(b);
    let map = |v: f64| {
        (span.start + (span.end - span.start).signum() * ((v - a) / gamma))
            .clamp(span.start.min(span.end), span.start.max(span.end))
    };
    // As in upstream, solve each one-turn side independently.
    for (lo, hi) in [(lower, s), (s, upper)] {
        if hi > lo {
            let start = map(lo);
            let end = map(hi);
            windows.push((start.min(end), start.max(end)));
        }
    }
    Ok(true)
}
