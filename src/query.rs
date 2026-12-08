//! Shared conservative chord bounds used by the geometric query algorithms.

use crate::{BoundingBox, Clothoid, Error, Point, geometry::phase_rounding_margin};

pub(crate) const MAX_QUERY_NODES: usize = 200_000;

pub(crate) fn default_tolerance(scale: f64) -> f64 {
    (1e-10 * scale).max(f64::MIN_POSITIVE)
}

pub(crate) fn check_tolerance(tolerance: f64) -> Result<(), Error> {
    if !tolerance.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    if tolerance <= 0.0 {
        return Err(Error::InvalidTolerance);
    }
    Ok(())
}

pub(crate) fn diff(a: Point, b: Point) -> Point {
    Point::new(a.x - b.x, a.y - b.y)
}
pub(crate) fn dot(a: Point, b: Point) -> f64 {
    a.x * b.x + a.y * b.y
}
pub(crate) fn cross(a: Point, b: Point) -> f64 {
    a.x * b.y - a.y * b.x
}
pub(crate) fn distance(a: Point, b: Point) -> f64 {
    (a.x - b.x).hypot(a.y - b.y)
}

/// Return the nearest fractional parameter on a finite chord.
pub(crate) fn chord_parameter(p: Point, a: Point, b: Point) -> f64 {
    let v = diff(b, a);
    let length = v.x.hypot(v.y);
    if length == 0.0 {
        return 0.0;
    }
    let direction = Point::new(v.x / length, v.y / length);
    (dot(diff(p, a), direction) / length).clamp(0.0, 1.0)
}

pub(crate) fn chord_point(a: Point, b: Point, t: f64) -> Point {
    Point::new((b.x - a.x).mul_add(t, a.x), (b.y - a.y).mul_add(t, a.y))
}

/// A restricted arc and a conservative box around its chord. An arc
/// with unit speed and bounded curvature K deviates from the linear
/// chord parametrization by at most K*h²/8 (linear interpolation error).
/// The triangle inequality also bounds this by h/2.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Interval {
    pub a: f64,
    pub b: f64,
    pub p: Point,
    pub q: Point,
    pub bounds: BoundingBox,
    pub deviation: f64,
    pub max_curvature: f64,
}

impl Interval {
    pub fn new(curve: &Clothoid, a: f64, b: f64) -> Result<Self, Error> {
        Self::with_points(curve, a, b, curve.position_at(a)?, curve.position_at(b)?)
    }

    fn with_points(curve: &Clothoid, a: f64, b: f64, p: Point, q: Point) -> Result<Self, Error> {
        let h = b - a;
        let max_curvature = curve
            .curvature_at(a)?
            .abs()
            .max(curve.curvature_at(b)?.abs());
        let dev = (0.125 * max_curvature * h * h).min(0.5 * h);
        let base = BoundingBox::between(p, q);
        let deviation = dev + base.rounding_margin(curve.length()) + phase_rounding_margin(curve);
        let bounds = base.padded(deviation);
        Ok(Self {
            a,
            b,
            p,
            q,
            bounds,
            deviation,
            max_curvature,
        })
    }

    pub fn length(&self) -> f64 {
        self.b - self.a
    }
    pub fn midpoint(&self) -> f64 {
        self.a + 0.5 * self.length()
    }
    pub fn split(&self, curve: &Clothoid) -> Result<(Self, Self), Error> {
        let m = self.midpoint();
        if m == self.a || m == self.b {
            return Err(Error::QueryLimit);
        }
        let p = curve.position_at(m)?;
        Ok((
            Self::with_points(curve, self.a, m, self.p, p)?,
            Self::with_points(curve, m, self.b, p, self.q)?,
        ))
    }

    pub fn point_lower_bound(&self, p: Point) -> f64 {
        let t = chord_parameter(p, self.p, self.q);
        let chord_distance = distance(p, chord_point(self.p, self.q, t));
        // Both bounds are conservative; their maximum is tighter.
        self.bounds
            .distance_lower(p)
            .max((chord_distance - self.deviation).max(0.0))
    }
}
