//! Line and circular-arc interpolation, corresponding to upstream
//! LineSegment::build_2P and CircleArc::build_G1/build_3P.
//! Original Clothoids: Enrico Bertolazzi and Marco Frego, BSD-2-Clause.

use crate::{Clothoid, Error, Point, Pose, fit::relative_angle};
use std::f64::consts::PI;

pub(crate) fn chord(a: Point, b: Point) -> Result<(f64, f64), Error> {
    if !a.is_finite() || !b.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let d = dx.hypot(dy);
    if d == 0. {
        return Err(Error::CoincidentEndpoints);
    }
    if !d.is_finite() {
        return Err(Error::NumericalRange);
    }
    Ok((d, dy.atan2(dx)))
}

fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        let z = x * x;
        1. - z / 6. + z * z / 120.
    } else {
        x.sin() / x
    }
}

impl Clothoid {
    /// Construct the straight segment joining two distinct points.
    pub fn segment_between(start: Point, end: Point) -> Result<Self, Error> {
        let (d, heading) = chord(start, end)?;
        Self::segment(
            Pose {
                position: start,
                heading,
            },
            d,
        )
    }

    /// Fit a circular arc to an initial pose and a final position.
    /// The principal finite forward arc is selected; an exactly
    /// backward chord has no finite solution. A line is a special case.
    pub fn fit_circle_g1(start: Pose, end: Point) -> Result<Self, Error> {
        if !start.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let (d, w) = chord(start.position, end)?;
        let half = relative_angle(w, start.heading);
        circle_from_half_turn(start, end, d, half)
    }

    /// Fit the circular arc through three ordered positions, including
    /// the intermediate point on the traversed arc. A straight line
    /// is returned for forward collinear data.
    pub fn fit_circle_three_points(start: Point, middle: Point, end: Point) -> Result<Self, Error> {
        let (a, wa) = chord(start, middle)?;
        let (_, wb) = chord(middle, end)?;
        let (d, w) = chord(start, end)?;
        let half = relative_angle(wb, wa);
        let pose = Pose {
            position: start,
            heading: w - half,
        };
        let curve = circle_from_half_turn(pose, end, d, half)?;
        let sub_half = relative_angle(wa, pose.heading);
        let s = a / sinc(sub_half);
        if s < 0. || s > curve.length() * (1. + 1e-12) {
            return Err(Error::NoConvergence);
        }
        let p = curve.position_at(s.min(curve.length()))?;
        if (p.x - middle.x).hypot(p.y - middle.y) > 1e-10 * curve.length().min(a.max(d)) {
            return Err(Error::NumericalRange);
        }
        Ok(curve)
    }
}

fn circle_from_half_turn(start: Pose, end: Point, d: f64, half: f64) -> Result<Clothoid, Error> {
    if PI - half.abs() <= 1e-12 {
        return Err(Error::NoConvergence);
    }
    let length = d / sinc(half);
    let k = 2. * half.sin() / d;
    if !length.is_finite() || !k.is_finite() {
        return Err(Error::NumericalRange);
    }
    let curve = Clothoid::circle_arc(start, k, length)?;
    let p = curve.end()?.pose.position;
    if (p.x - end.x).hypot(p.y - end.y) > 1e-10 * d {
        return Err(Error::NumericalRange);
    }
    Ok(curve)
}
