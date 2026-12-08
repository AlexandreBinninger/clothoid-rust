//! Piecewise-linear geometry and curve approximation.
//!
//! Corresponds to PolyLine in Bertolazzi and Frego's Clothoids library.
//! Reuses the port's G0 composite curve and cached AABB hierarchy.

use crate::{
    ArcLengthCurve, BoundingBox, Clothoid, CompositeCurve, Continuity, CurveSample, Error,
    Intersection, Point, Pose, Projection,
};

/// A nonempty piecewise-linear planar curve. Consecutive duplicate
/// points are rejected. Interior joins use the preceding segment's
/// tangent, as on the shared composite curve.
#[derive(Debug, Clone, PartialEq)]
pub struct PolyLine {
    vertices: Vec<Point>,
    curve: CompositeCurve,
}

impl PolyLine {
    pub fn from_points(points: &[Point]) -> Result<Self, Error> {
        if points.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        if points.iter().any(|p| !p.is_finite()) {
            return Err(Error::NonFiniteInput);
        }
        let segments = points
            .windows(2)
            .map(|p| {
                let dx = p[1].x - p[0].x;
                let dy = p[1].y - p[0].y;
                let l = dx.hypot(dy);
                if l == 0. {
                    return Err(Error::CoincidentEndpoints);
                }
                if !l.is_finite() {
                    return Err(Error::NumericalRange);
                }
                Clothoid::segment(
                    Pose {
                        position: p[0],
                        heading: dy.atan2(dx),
                    },
                    l,
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            vertices: points.to_vec(),
            curve: CompositeCurve::new(segments, Continuity::G0)?,
        })
    }

    /// Approximate a clothoid by chords with a prescribed spatial
    /// deviation bound. Circles use their exact sagitta formula;
    /// general clothoids use the maximum-curvature interpolation bound.
    pub fn from_clothoid(curve: &Clothoid, tolerance: f64) -> Result<Self, Error> {
        Self::approximate(std::slice::from_ref(curve), tolerance)
    }

    /// Approximate each segment individually and preserve original joins.
    pub fn from_composite(curve: &CompositeCurve, tolerance: f64) -> Result<Self, Error> {
        Self::approximate(curve.segments(), tolerance)
    }

    fn approximate(segments: &[Clothoid], tolerance: f64) -> Result<Self, Error> {
        crate::query::check_tolerance(tolerance)?;
        let mut points = vec![segments.first().ok_or(Error::EmptyCurve)?.start().position];
        for curve in segments {
            if curve.length() == 0. {
                continue;
            }
            let k = curve
                .initial_curvature()
                .abs()
                .max(curve.curvature_at(curve.length())?.abs());
            let count = if k == 0. {
                1.
            } else if curve.curvature_rate() == 0. {
                // sagitta = 2 sin²(turn/4)/|kappa|; cap the
                // chord at a half turn, including for large tolerances.
                let angle = 4. * (0.5 * k * tolerance).clamp(0., 0.5).sqrt().asin();
                (curve.length() * k / angle).ceil().max(1.)
            } else {
                // Unit-speed linear interpolation error <= K h²/8.
                let by_error = curve.length() * ((k / tolerance) / 8.).sqrt();
                let by_turn = curve.length() * k / std::f64::consts::PI;
                by_error.max(by_turn).ceil().max(1.)
            };
            let remaining = crate::query::MAX_QUERY_NODES.saturating_sub(points.len() - 1);
            if !count.is_finite() || count > remaining as f64 {
                return Err(Error::QueryLimit);
            }
            let n = count as usize;
            for i in 1..=n {
                let s = curve.length() * (i as f64 / n as f64);
                points.push(curve.position_at(s)?);
            }
        }
        Self::from_points(&points)
    }

    pub fn vertices(&self) -> &[Point] {
        &self.vertices
    }
    pub fn as_composite(&self) -> &CompositeCurve {
        &self.curve
    }
    pub fn length(&self) -> f64 {
        self.curve.length()
    }
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.curve.sample(s)
    }
    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        self.curve.bounding_box()
    }
    pub fn project(&self, p: Point) -> Result<Projection, Error> {
        self.curve.project(p)
    }
    pub fn distance_to(&self, p: Point) -> Result<f64, Error> {
        self.curve.distance_to(p)
    }
    pub fn intersections(&self, other: &Self) -> Result<Vec<Intersection>, Error> {
        self.curve.intersections(&other.curve)
    }

    fn from_lines(curve: CompositeCurve) -> Result<Self, Error> {
        let mut vertices: Vec<_> = curve
            .segments()
            .iter()
            .map(|c| c.start().position)
            .collect();
        vertices.push(
            curve
                .segments()
                .last()
                .ok_or(Error::EmptyCurve)?
                .end()?
                .pose
                .position,
        );
        Ok(Self { vertices, curve })
    }
    pub fn trimmed(&self, start: f64, end: f64) -> Result<Self, Error> {
        Self::from_lines(self.curve.trimmed(start, end)?)
    }
    pub fn reversed(&self) -> Result<Self, Error> {
        Self::from_lines(self.curve.reversed()?)
    }
    pub fn translated(&self, dx: f64, dy: f64) -> Result<Self, Error> {
        Self::from_lines(self.curve.translated(dx, dy)?)
    }
    pub fn rotated(&self, angle: f64, center: Point) -> Result<Self, Error> {
        Self::from_lines(self.curve.rotated(angle, center)?)
    }
    pub fn scaled(&self, factor: f64, center: Point) -> Result<Self, Error> {
        Self::from_lines(self.curve.scaled(factor, center)?)
    }
}

impl ArcLengthCurve for PolyLine {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
}
