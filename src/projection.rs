//! Point-to-curve distance and projection.
//!
//! The reference mathematical work is Marco Frego and Enrico Bertolazzi,
//! *Point-Clothoid Distance and Projection Computation* (2019),
//! <https://doi.org/10.1137/18M1200439>. This initial Rust port uses
//! analytic line/circle solutions and bounded geometric branch-and-bound.

use crate::{
    Clothoid, CompositeCurve, Error, Point,
    geometry::reduced_heading,
    query::{
        Interval, MAX_QUERY_NODES, check_tolerance, chord_parameter, default_tolerance, diff,
        distance, dot,
    },
};
use std::{
    cmp::Ordering,
    collections::BinaryHeap,
    f64::consts::{FRAC_PI_2, TAU},
};

/// Closest point on a finite curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projection {
    /// Arc length on the curve (global for a composite).
    pub s: f64,
    pub point: Point,
    pub distance: f64,
    /// Left-normal component of query minus projected point. At a boundary
    /// minimizer this need not equal the signed Euclidean distance.
    pub lateral: f64,
}

#[derive(Clone, Copy)]
struct Candidate {
    s: f64,
    p: Point,
    d: f64,
}

impl Candidate {
    fn new(curve: &Clothoid, s: f64, query: Point) -> Result<Self, Error> {
        let p = curve.position_at(s)?;
        let d = distance(query, p);
        if !d.is_finite() {
            return Err(Error::NumericalRange);
        }
        Ok(Self { s, p, d })
    }
    fn better(self, other: Self) -> Self {
        if self.d < other.d || (self.d == other.d && self.s < other.s) {
            self
        } else {
            other
        }
    }
}

#[derive(Clone, Copy)]
struct Node {
    interval: Interval,
    lower: f64,
}
impl PartialEq for Node {
    fn eq(&self, other: &Self) -> bool {
        self.lower.total_cmp(&other.lower) == Ordering::Equal
    }
}
impl Eq for Node {}
impl Ord for Node {
    fn cmp(&self, other: &Self) -> Ordering {
        other.lower.total_cmp(&self.lower)
    }
}
impl PartialOrd for Node {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Clothoid {
    /// Globally search the finite curve using a length-scaled distance
    /// tolerance. Lines and ordinary circular arcs have analytic solutions.
    pub fn project(&self, point: Point) -> Result<Projection, Error> {
        self.project_with_tolerance(point, default_tolerance(self.length()))
    }

    /// Search for a closest point with the specified absolute distance
    /// tolerance (subject to floating-point rounding). If the bounded
    /// search cannot certify this tolerance, return `QueryLimit`.
    pub fn project_with_tolerance(
        &self,
        query: Point,
        tolerance: f64,
    ) -> Result<Projection, Error> {
        if !query.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        check_tolerance(tolerance)?;
        let l = self.length();
        let first = Candidate::new(self, 0., query)?;
        let mut best = first;
        if l == 0.0 {
            return finish(self, best, query);
        }
        best = best.better(Candidate::new(self, l, query)?);
        if self.curvature_rate() == 0.0 {
            if self.initial_curvature() == 0.0 {
                let theta = reduced_heading(self, 0.)?;
                let (sin, cos) = theta.sin_cos();
                let s = dot(diff(query, first.p), Point::new(cos, sin)).clamp(0., l);
                return finish(self, best.better(Candidate::new(self, s, query)?), query);
            }
            if let Some(candidate) = circle_candidate(self, query)? {
                return finish(self, best.better(candidate), query);
            }
        }

        let root = Interval::new(self, 0., l)?;
        // Avoid claiming accuracy finer than the arithmetic resolution of
        // the coordinates or distance. The rounding allowance is explicit.
        let tol = tolerance.max(
            root.bounds
                .rounding_margin(l.max(best.d).max(query.x.abs()).max(query.y.abs()))
                * 4.,
        );
        best = improve(self, &root, query, best)?;
        let mut queue = BinaryHeap::new();
        let lower = root.point_lower_bound(query);
        if lower < best.d - tol {
            queue.push(Node {
                interval: root,
                lower,
            });
        }
        let mut count = 0;
        while let Some(node) = queue.pop() {
            if node.lower >= best.d - tol {
                break;
            }
            if count >= MAX_QUERY_NODES {
                return Err(Error::QueryLimit);
            }
            count += 1;
            let (left, right) = node.interval.split(self)?;
            for interval in [left, right] {
                let lower = interval.point_lower_bound(query);
                if lower >= best.d - tol {
                    continue;
                }
                best = improve(self, &interval, query, best)?;
                if lower < best.d - tol {
                    queue.push(Node { interval, lower });
                }
            }
        }
        // Refine within the entire domain where the local stationary
        // equation is well-conditioned, but never worsen the distance.
        let refined = refine(self, query, best, 0., l)?;
        // At an exact distance tie prefer the refined stationary parameter
        // (rather than a slightly earlier, less stationary sample).
        if refined.d <= best.d {
            best = refined;
        }
        finish(self, best, query)
    }

    pub fn distance_to(&self, point: Point) -> Result<f64, Error> {
        Ok(self.project(point)?.distance)
    }
}

fn finish(curve: &Clothoid, best: Candidate, query: Point) -> Result<Projection, Error> {
    let (sin, cos) = reduced_heading(curve, best.s)?.sin_cos();
    let lateral = dot(diff(query, best.p), Point::new(-sin, cos));
    if !lateral.is_finite() {
        return Err(Error::NumericalRange);
    }
    Ok(Projection {
        s: best.s,
        point: best.p,
        distance: best.d,
        lateral,
    })
}

/// Analytic projection to a circular arc. Fall back to branch-and-bound
/// for a nearly straight nonzero-curvature arc, where forming the center
/// can lose the small sagitta to cancellation.
fn circle_candidate(curve: &Clothoid, query: Point) -> Result<Option<Candidate>, Error> {
    let k = curve.initial_curvature();
    if (k * curve.length()).abs() < 1e-5 {
        return Ok(None);
    }
    let (sin, cos) = reduced_heading(curve, 0.)?.sin_cos();
    let p = curve.start().position;
    // Compute radial vector from the query in the start-relative frame.
    // Avoid subtracting two large world-space center coordinates.
    let radial = Point::new(query.x - p.x + sin / k, query.y - p.y - cos / k);
    if !radial.is_finite() {
        return Ok(None);
    }
    if radial.x == 0.0 && radial.y == 0.0 {
        return Ok(Some(Candidate::new(curve, 0., query)?));
    }
    let desired = radial.y.atan2(radial.x) + k.signum() * FRAC_PI_2;
    let heading = sin.atan2(cos);
    let turn = (k.signum() * (desired - heading)).rem_euclid(TAU);
    let s = (turn / k.abs()).min(curve.length());
    Ok(Some(Candidate::new(curve, s, query)?))
}

fn improve(
    curve: &Clothoid,
    interval: &Interval,
    query: Point,
    best: Candidate,
) -> Result<Candidate, Error> {
    let t = chord_parameter(query, interval.p, interval.q);
    if !t.is_finite() {
        return Err(Error::NumericalRange);
    }
    let s = (interval.a + interval.length() * t).clamp(interval.a, interval.b);
    let candidate = Candidate::new(curve, s, query)?;
    let candidate = refine(curve, query, candidate, interval.a, interval.b)?;
    Ok(best.better(candidate))
}

/// Newton refinement of the orthogonality condition, constrained to an
/// interval and accepted only when distance does not increase.
fn refine(
    curve: &Clothoid,
    query: Point,
    mut c: Candidate,
    a: f64,
    b: f64,
) -> Result<Candidate, Error> {
    for _ in 0..12 {
        let (sin, cos) = reduced_heading(curve, c.s)?.sin_cos();
        let residual = diff(c.p, query);
        let f = dot(residual, Point::new(cos, sin));
        let df = 1. + curve.curvature_at(c.s)? * dot(residual, Point::new(-sin, cos));
        if !df.is_finite() || df <= 0.0 || !f.is_finite() {
            break;
        }
        let mut delta = -f / df;
        let mut next = None;
        for _ in 0..8 {
            let s = (c.s + delta).clamp(a, b);
            if s == c.s {
                break;
            }
            let candidate = Candidate::new(curve, s, query)?;
            if candidate.d <= c.d {
                next = Some(candidate);
                break;
            }
            delta *= 0.5;
        }
        let Some(candidate) = next else {
            break;
        };
        let converged = (candidate.s - c.s).abs() <= 4. * f64::EPSILON * curve.length();
        c = candidate;
        if converged {
            break;
        }
    }
    Ok(c)
}

impl CompositeCurve {
    pub fn project(&self, point: Point) -> Result<Projection, Error> {
        self.project_with_tolerance(point, default_tolerance(self.length()))
    }
    pub fn project_with_tolerance(
        &self,
        point: Point,
        tolerance: f64,
    ) -> Result<Projection, Error> {
        if !point.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        check_tolerance(tolerance)?;
        let mut best: Option<Projection> = None;
        let mut begin = 0.;
        for (segment, &end) in self.segments().iter().zip(self.segment_ends()) {
            let lower = segment.bounding_box()?.distance_lower(point);
            if best.is_none_or(|b| lower < b.distance) {
                let mut candidate = segment.project_with_tolerance(point, tolerance)?;
                candidate.s = if candidate.s == segment.length() {
                    end
                } else {
                    begin + candidate.s
                };
                if best.is_none_or(|b| candidate.distance < b.distance) {
                    best = Some(candidate);
                }
            }
            begin = end;
        }
        best.ok_or(Error::EmptyCurve)
    }
    pub fn distance_to(&self, point: Point) -> Result<f64, Error> {
        Ok(self.project(point)?.distance)
    }
}
