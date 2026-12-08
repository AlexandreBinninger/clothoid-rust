//! Geometric transformations and axis-aligned bounding boxes for the
//! Clothoids Rust port.

use crate::{Clothoid, CompositeCurve, Error, Point, Pose};
use std::f64::consts::{FRAC_PI_2, TAU};

/// An immutable axis-aligned bounding box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoundingBox {
    min: Point,
    max: Point,
}

impl BoundingBox {
    pub fn new(min: Point, max: Point) -> Result<Self, Error> {
        if !min.is_finite() || !max.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if min.x > max.x || min.y > max.y {
            return Err(Error::InvalidBounds);
        }
        Ok(Self { min, max })
    }

    pub fn from_points(a: Point, b: Point) -> Result<Self, Error> {
        if !a.is_finite() || !b.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        Ok(Self::between(a, b))
    }

    pub(crate) fn between(a: Point, b: Point) -> Self {
        Self {
            min: Point::new(a.x.min(b.x), a.y.min(b.y)),
            max: Point::new(a.x.max(b.x), a.y.max(b.y)),
        }
    }

    pub fn min(&self) -> Point {
        self.min
    }
    pub fn max(&self) -> Point {
        self.max
    }
    pub fn width(&self) -> f64 {
        self.max.x - self.min.x
    }
    pub fn height(&self) -> f64 {
        self.max.y - self.min.y
    }

    pub fn contains(&self, point: Point) -> bool {
        self.min.x <= point.x
            && point.x <= self.max.x
            && self.min.y <= point.y
            && point.y <= self.max.y
    }

    /// Inclusive intersection: touching boundaries count as intersecting.
    pub fn intersects(&self, other: &Self) -> bool {
        self.min.x <= other.max.x
            && other.min.x <= self.max.x
            && self.min.y <= other.max.y
            && other.min.y <= self.max.y
    }

    pub fn union(&self, other: &Self) -> Self {
        Self {
            min: Point::new(self.min.x.min(other.min.x), self.min.y.min(other.min.y)),
            max: Point::new(self.max.x.max(other.max.x), self.max.y.max(other.max.y)),
        }
    }

    pub fn expanded(&self, margin: f64) -> Result<Self, Error> {
        if !margin.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if margin < 0.0 {
            return Err(Error::InvalidBounds);
        }
        if margin == 0.0 {
            return Ok(*self);
        }
        Ok(self.padded(margin))
    }

    pub fn distance_to_point(&self, point: Point) -> Result<f64, Error> {
        if !point.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let distance = self.distance_lower(point);
        if distance.is_finite() {
            Ok(distance)
        } else {
            Err(Error::NumericalRange)
        }
    }

    pub(crate) fn distance_lower(&self, p: Point) -> f64 {
        let dx = (self.min.x - p.x).max(p.x - self.max.x).max(0.0);
        let dy = (self.min.y - p.y).max(p.y - self.max.y).max(0.0);
        dx.hypot(dy)
    }

    pub(crate) fn include(&mut self, p: Point) {
        self.min.x = self.min.x.min(p.x);
        self.min.y = self.min.y.min(p.y);
        self.max.x = self.max.x.max(p.x);
        self.max.y = self.max.y.max(p.y);
    }

    /// Saturating, outward-rounded padding for conservative pruning.
    pub(crate) fn padded(&self, margin: f64) -> Self {
        let lower = |x: f64| x.next_down().max(-f64::MAX);
        let upper = |x: f64| x.next_up().min(f64::MAX);
        Self {
            min: Point::new(lower(self.min.x - margin), lower(self.min.y - margin)),
            max: Point::new(upper(self.max.x + margin), upper(self.max.y + margin)),
        }
    }

    pub(crate) fn rounding_margin(&self, scale: f64) -> f64 {
        32.0 * f64::EPSILON
            * scale
                .abs()
                .max(self.min.x.abs())
                .max(self.min.y.abs())
                .max(self.max.x.abs())
                .max(self.max.y.abs())
    }
}

impl Clothoid {
    /// Translate by a finite displacement.
    pub fn translated(&self, dx: f64, dy: f64) -> Result<Self, Error> {
        if !dx.is_finite() || !dy.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let start = self.start();
        transformed(
            self,
            Point::new(start.position.x + dx, start.position.y + dy),
            start.heading,
            1.0,
        )
    }

    /// Rotate counterclockwise by `angle` radians about `center`.
    pub fn rotated(&self, angle: f64, center: Point) -> Result<Self, Error> {
        if !angle.is_finite() || !center.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if angle == 0.0 {
            return Ok(*self);
        }
        let start = self.start();
        let (sin, cos) = angle.sin_cos();
        let x = start.position.x - center.x;
        let y = start.position.y - center.y;
        let point = Point::new(
            center.x + (cos * x - sin * y),
            center.y + (sin * x + cos * y),
        );
        let heading = if start.heading.abs().max(angle.abs()) > 1e6 {
            let (s, c) = start.heading.sin_cos();
            (s * cos + c * sin).atan2(c * cos - s * sin)
        } else {
            start.heading + angle
        };
        transformed(self, point, heading, 1.0)
    }

    /// Uniform scaling by a strictly positive factor about a fixed point.
    /// Length scales by f, curvature by 1/f, and curvature rate by 1/f².
    pub fn scaled(&self, factor: f64, center: Point) -> Result<Self, Error> {
        if !factor.is_finite() || !center.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if factor <= 0.0 {
            return Err(Error::InvalidScale);
        }
        if factor == 1.0 {
            return Ok(*self);
        }
        let start = self.start();
        let point = Point::new(
            (start.position.x - center.x).mul_add(factor, center.x),
            (start.position.y - center.y).mul_add(factor, center.y),
        );
        transformed(self, point, start.heading, factor)
    }

    /// Restrict to `[start, end]`, rebasing arc length to zero.
    /// Zero-length subcurves are allowed.
    pub fn trimmed(&self, start: f64, end: f64) -> Result<Self, Error> {
        validate_interval(self.length(), start, end)?;
        let mut state = self.sample(start)?;
        // Preserve the actual tangent when an enormous unwrapped
        // heading cannot represent a small turn in a single f64.
        if start != 0. && state.pose.heading.abs() > 1e6 {
            state.pose.heading = reduced_heading(self, start)?;
        }
        Clothoid::new(
            state.pose,
            state.curvature,
            self.curvature_rate(),
            end - start,
        )
    }

    /// Split into two subcurves. At a boundary one part has zero length.
    pub fn split_at(&self, s: f64) -> Result<(Self, Self), Error> {
        Ok((self.trimmed(0.0, s)?, self.trimmed(s, self.length())?))
    }

    /// Tight axis-aligned bounds, including interior extrema.
    ///
    /// On either side of an inflection, the absolute curvature is
    /// monotone. Successive extrema of the same type are therefore
    /// monotone, so only the first and last cardinal-heading crossings
    /// need to be evaluated (even for multi-turn curves).
    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        bounds_with(self, |s| self.position_at(s), self.length())
    }
}

fn transformed(
    curve: &Clothoid,
    position: Point,
    heading: f64,
    factor: f64,
) -> Result<Clothoid, Error> {
    let length = curve.length() * factor;
    let kappa = curve.initial_curvature() / factor;
    let rate = (curve.curvature_rate() / factor) / factor;
    if !position.is_finite()
        || !heading.is_finite()
        || !length.is_finite()
        || !kappa.is_finite()
        || !rate.is_finite()
        || (curve.length() != 0.0 && length == 0.0)
        || (curve.initial_curvature() != 0.0 && kappa == 0.0)
        || (curve.curvature_rate() != 0.0 && rate == 0.0)
    {
        return Err(Error::NumericalRange);
    }
    Clothoid::new(Pose { position, heading }, kappa, rate, length)
}

pub(crate) fn validate_interval(length: f64, start: f64, end: f64) -> Result<(), Error> {
    if !start.is_finite() || !end.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    if start < 0.0 || end < start || end > length {
        return Err(Error::ParameterOutOfRange);
    }
    Ok(())
}

impl CompositeCurve {
    pub fn translated(&self, dx: f64, dy: f64) -> Result<Self, Error> {
        self.map_segments(|c| c.translated(dx, dy))
    }

    pub fn rotated(&self, angle: f64, center: Point) -> Result<Self, Error> {
        self.map_segments(|c| c.rotated(angle, center))
    }

    pub fn scaled(&self, factor: f64, center: Point) -> Result<Self, Error> {
        self.map_segments(|c| c.scaled(factor, center))
    }

    fn map_segments(
        &self,
        f: impl Fn(&Clothoid) -> Result<Clothoid, Error>,
    ) -> Result<Self, Error> {
        let segments = self
            .segments()
            .iter()
            .map(f)
            .collect::<Result<Vec<_>, _>>()?;
        Self::new(segments, self.continuity())
    }

    /// Trim a nonempty interval, retaining the original interior joins.
    pub fn trimmed(&self, start: f64, end: f64) -> Result<Self, Error> {
        validate_interval(self.length(), start, end)?;
        if start == end {
            return Err(Error::EmptyCurve);
        }
        let mut segments = Vec::new();
        let mut begin = 0.0;
        for (curve, &finish) in self.segments().iter().zip(self.segment_ends()) {
            if start < finish && end > begin {
                let local_start = (start - begin).max(0.0).min(curve.length());
                let local_end = if end >= finish {
                    curve.length()
                } else {
                    (end - begin).min(curve.length())
                };
                if local_end <= local_start {
                    return Err(Error::NumericalRange);
                }
                segments.push(curve.trimmed(local_start, local_end)?);
            }
            begin = finish;
        }
        Self::new(segments, self.continuity())
    }

    /// Split at an interior parameter. Composite parts must be nonempty.
    pub fn split_at(&self, s: f64) -> Result<(Self, Self), Error> {
        Ok((self.trimmed(0.0, s)?, self.trimmed(s, self.length())?))
    }

    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        self.spatial_index()?
            .bounding_box()
            .ok_or(Error::EmptyCurve)
    }
}

/// Reduced geometric tangent heading, avoiding loss of a small increment
/// when a supplied initial heading is very large.
pub(crate) fn reduced_heading(curve: &Clothoid, s: f64) -> Result<f64, Error> {
    let b = curve.initial_curvature() * s;
    let rate = curve.curvature_rate();
    let half_rate = 0.5 * rate;
    let p = crate::curve::half_rate_product(rate, s);
    let a = p * s;
    let start = curve.start().heading;
    // Ordinary geometry needs neither a compensated phase split nor
    // trigonometric reduction. All callers use periodic angles.
    if start.abs() + b.abs() + a.abs() <= 16. {
        return curve.heading_at(s);
    }
    let b_lo = curve.initial_curvature().mul_add(s, -b);
    let p_lo = if crate::curve::needs_rescaled_half_rate(rate, s) {
        0.5 * rate.mul_add(s, -2. * p)
    } else {
        half_rate.mul_add(s, -p)
    };
    let a_lo = p.mul_add(s, -a) + p_lo * s;
    if !b.is_finite() || !a.is_finite() || !b_lo.is_finite() || !a_lo.is_finite() {
        return Err(Error::NumericalRange);
    }
    let (mut sin, mut cos) = curve.start().heading.sin_cos();
    for phase in [b, b_lo, a, a_lo] {
        if phase == 0.0 {
            continue;
        }
        let (s, c) = phase.sin_cos();
        (sin, cos) = (sin * c + cos * s, cos * c - sin * s);
    }
    Ok(sin.atan2(cos))
}

/// Additional position allowance for very large dimensionless phases.
/// Rounding the scaled quadratic/linear Fresnel coefficients perturbs
/// phase by O(eps*(|a|+|b|)). Integration by parts bounds weighted
/// oscillatory integrals by O(1/sqrt(|a|)), or O(1/min|phase'|) away
/// from a stationary point. Use a conservative envelope for bounds.
pub(crate) fn phase_rounding_margin(curve: &Clothoid) -> f64 {
    if curve.curvature_rate() == 0.0 {
        return 0.0;
    }
    let l = curve.length();
    let a = (crate::curve::half_rate_product(curve.curvature_rate(), l) * l).abs();
    let b = (curve.initial_curvature() * l).abs();
    let magnitude = a + b;
    if magnitude <= 1e6 {
        return 0.0;
    }
    let mut denom = a.sqrt().max(1.0);
    if let Ok(k1) = curve.curvature_at(l) {
        let k0 = curve.initial_curvature();
        if k0.signum() == k1.signum() {
            denom = denom.max(k0.abs().min(k1.abs()) * l);
        }
    }
    (64.0 * f64::EPSILON * (magnitude / denom)) * l
}

/// Invert the integral of a positive linear speed profile on [0,1].
/// The speed values need not be normalized.
pub(crate) fn linear_speed_inverse(v0: f64, v1: f64, fraction: f64) -> f64 {
    if fraction <= 0.0 {
        return 0.0;
    }
    if fraction >= 1.0 {
        return 1.0;
    }
    let scale = v0.max(v1);
    let a = v0 / scale;
    let b = v1 / scale;
    let integral = 0.5 * (a + b) * fraction;
    let disc = (a * a + 2.0 * (b - a) * integral).max(0.0).sqrt();
    (2.0 * integral / (a + disc)).clamp(0.0, 1.0)
}

/// Evaluate the first and last crossing of each cardinal heading on
/// each monotonic heading interval. The same extrema apply to regular
/// parallel offsets because their tangent is parallel to the base.
pub(crate) fn bounds_with(
    curve: &Clothoid,
    position: impl Fn(f64) -> Result<Point, Error>,
    scale: f64,
) -> Result<BoundingBox, Error> {
    let length = curve.length();
    let mut bounds = BoundingBox::between(position(0.0)?, position(length)?);
    if length == 0.0 {
        return Ok(bounds);
    }
    let dk = curve.curvature_rate();
    let inflection = -curve.initial_curvature() / dk;
    let split = dk != 0.0 && inflection > 0.0 && inflection < length;
    let intervals = if split {
        [(0.0, inflection), (inflection, length)]
    } else {
        [(0.0, length), (length, length)]
    };
    for (lo, hi) in intervals {
        if hi <= lo {
            continue;
        }
        let k0 = curve.curvature_at(lo)?;
        let k1 = curve.curvature_at(hi)?;
        let h = hi - lo;
        let turn = (0.5 * k0.abs() + 0.5 * k1.abs()) * h;
        if !turn.is_finite() {
            return Err(Error::NumericalRange);
        }
        if turn == 0.0 {
            continue;
        }
        bounds.include(position(lo)?);
        bounds.include(position(hi)?);
        let dir = if k0.abs() >= k1.abs() {
            k0.signum()
        } else {
            k1.signum()
        };
        for (anchor, sign, va, vb) in [
            (lo, dir, k0.abs(), k1.abs()),
            (hi, -dir, k1.abs(), k0.abs()),
        ] {
            let heading = reduced_heading(curve, anchor)?;
            for i in 0..4 {
                let target = i as f64 * FRAC_PI_2;
                let change = (sign * (target - heading)).rem_euclid(TAU);
                if change <= turn {
                    let fraction = linear_speed_inverse(va, vb, change / turn);
                    let s = if anchor == lo {
                        lo + h * fraction
                    } else {
                        hi - h * fraction
                    };
                    bounds.include(position(s.clamp(lo, hi))?);
                }
            }
        }
    }
    Ok(bounds.padded(bounds.rounding_margin(scale) + phase_rounding_margin(curve)))
}
