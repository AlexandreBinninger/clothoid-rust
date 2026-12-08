//! Point-to-curve distance and projection.
//!
//! Upstream iteration adapted from ClothoidDistance.cc.
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.
//!
//! The reference mathematical work is Marco Frego and Enrico Bertolazzi,
//! *Point-Clothoid Distance and Projection Computation* (2019),
//! <https://doi.org/10.1137/18M1200439>. This initial Rust port uses
//! analytic line/circle solutions, upstream search windows and
//! bounded geometric refinement.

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
    f64::consts::{FRAC_PI_2, PI, TAU},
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
    /// Search for the nearest point using the upstream specialized algorithm
    /// and a bounded fallback. Lines and circles have analytic solutions.
    /// Use project_with_tolerance for explicit distance-bound verification.
    pub fn project(&self, point: Point) -> Result<Projection, Error> {
        self.project_impl(point, default_tolerance(self.length()), false)
    }

    /// Search for a closest point with the specified absolute distance
    /// tolerance (subject to floating-point rounding). If the bounded
    /// search cannot certify this tolerance, return `QueryLimit`.
    pub fn project_with_tolerance(
        &self,
        query: Point,
        tolerance: f64,
    ) -> Result<Projection, Error> {
        self.project_impl(query, tolerance, true)
    }

    fn project_impl(
        &self,
        query: Point,
        tolerance: f64,
        verify: bool,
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

        let windows = crate::projection_windows::windows(self, query).unwrap_or(None);
        // The original projection algorithm solves each one-turn window
        // from its endpoint distance derivatives. Use the bounded search
        // whenever an iteration fails, or when explicit verification
        // was requested.
        if !verify && let Some(windows) = &windows {
            let mut candidate = best;
            let mut converged = true;
            for &(a, b) in windows {
                if let Some(next) = project_window(self, query, a, b, tolerance)? {
                    candidate = candidate.better(next);
                } else {
                    converged = false;
                    break;
                }
            }
            if converged {
                return finish(self, candidate, query);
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
        let mut queue = BinaryHeap::new();
        for (a, b) in windows.unwrap_or_else(|| vec![(0., l)]) {
            let interval = Interval::new(self, a, b)?;
            best = best.better(Candidate::new(self, a, query)?);
            best = best.better(Candidate::new(self, b, query)?);
            best = improve(self, &interval, query, best)?;
            let lower = interval.point_lower_bound(query);
            if lower < best.d - tol {
                queue.push(Node { interval, lower });
            }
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

// Frego–Bertolazzi's osculating-circle step, adapted from
// ClothoidDistance.cc (BSD-2-Clause, see LICENSE-UPSTREAM).
fn circle_step(tangent: f64, normal: f64, k: f64) -> f64 {
    let x = normal * k;
    if 1. + 2. * x > 0. {
        let t = tangent / (1. + x);
        let z = t * k;
        if z.abs() < 1e-6 {
            -t * (1. - z * z / 3.)
        } else {
            -z.atan() / k
        }
    } else {
        let mut angle = tangent.atan2(normal + 1. / k);
        if k < 0. {
            angle += if angle < 0. { PI } else { -PI };
        }
        -angle / k
    }
}

fn local_components(
    curve: &Clothoid,
    query: Point,
    c: Candidate,
) -> Result<(f64, f64, f64), Error> {
    let (sin, cos) = reduced_heading(curve, c.s)?.sin_cos();
    let r = diff(c.p, query);
    Ok((
        dot(r, Point::new(cos, sin)),
        dot(r, Point::new(-sin, cos)),
        curve.curvature_at(c.s)?,
    ))
}

// Upstream's QC2 / standard3 iteration, restricted to a single turn.
fn circle_iter(
    curve: &Clothoid,
    query: Point,
    mut c: Candidate,
    a: f64,
    b: f64,
    eps: f64,
) -> Result<Option<Candidate>, Error> {
    let mut outside = 0;
    for _ in 0..20 {
        let (t, n, k) = local_components(curve, query, c)?;
        let ds = circle_step(t, n, k);
        if !ds.is_finite() {
            break;
        }
        let next = c.s + ds;
        if next < a - eps || next > b + eps {
            outside += 1;
            if outside >= 2 {
                break;
            }
        } else {
            outside = 0;
        }
        c = Candidate::new(curve, next.clamp(a, b), query)?;
        if ds.abs() <= eps {
            let (t, n, k) = local_components(curve, query, c)?;
            // Reject maxima or nonstationary rounded steps. The generic
            // verifier is available for genuinely ambiguous windows.
            let curvature_term = n * k;
            if curvature_term.is_finite()
                && 1. + curvature_term >= 0.
                && t.abs() <= 4. * eps * (1. + curvature_term.abs())
            {
                return Ok(Some(c));
            }
            break;
        }
    }
    Ok(None)
}

// Endpoint derivative tests and midpoint fallback from QC1 / standard2.
fn project_window(
    curve: &Clothoid,
    query: Point,
    a: f64,
    b: f64,
    tolerance: f64,
) -> Result<Option<Candidate>, Error> {
    let eps = tolerance
        .min(1e-12 * curve.length())
        .max(8. * f64::EPSILON * curve.length());
    let left = Candidate::new(curve, a, query)?;
    let right = Candidate::new(curve, b, query)?;
    let left_decreasing = local_components(curve, query, left)?.0 < 0.;
    let right_increasing = local_components(curve, query, right)?.0 > 0.;
    let mut best = left.better(right);
    for (eligible, seed) in [(left_decreasing, left), (right_increasing, right)] {
        if eligible {
            let Some(c) = circle_iter(curve, query, seed, a, b, eps)? else {
                return Ok(None);
            };
            best = best.better(c);
        }
    }
    if !left_decreasing && !right_increasing {
        let mid = Candidate::new(curve, a + 0.5 * (b - a), query)?;
        let Some(c) = circle_iter(curve, query, mid, a, b, eps)? else {
            return Ok(None);
        };
        best = best.better(c);
    }
    Ok(Some(best))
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

/// Osculating-circle refinement of the orthogonality condition, constrained to an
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
        let mut delta = circle_step(
            f,
            dot(residual, Point::new(-sin, cos)),
            curve.curvature_at(c.s)?,
        );
        if !delta.is_finite() {
            delta = -f / df;
        }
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
        self.project_impl(point, default_tolerance(self.length()), false)
    }
    pub fn project_with_tolerance(
        &self,
        point: Point,
        tolerance: f64,
    ) -> Result<Projection, Error> {
        self.project_impl(point, tolerance, true)
    }
    fn project_impl(
        &self,
        point: Point,
        tolerance: f64,
        verify: bool,
    ) -> Result<Projection, Error> {
        if !point.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        check_tolerance(tolerance)?;
        let mut best: Option<Projection> = None;
        self.spatial_index()?
            .visit_nearest(point, |index, _lower| {
                let segment = &self.segments()[index];
                let mut candidate = segment.project_impl(point, tolerance, verify)?;
                candidate.s = self.global_parameter(index, candidate.s);
                if best.is_none_or(|b| {
                    candidate.distance < b.distance
                        || (candidate.distance == b.distance && candidate.s < b.s)
                }) {
                    best = Some(candidate);
                }
                Ok(best.map_or(f64::INFINITY, |b| b.distance))
            })?;
        best.ok_or(Error::EmptyCurve)
    }
    pub fn distance_to(&self, point: Point) -> Result<f64, Error> {
        Ok(self.project(point)?.distance)
    }
}
