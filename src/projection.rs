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
    AabbTree, Clothoid, CompositeCurve, CompositeOffsetCurve, Error, OffsetCurve, Point,
    bounding_triangle::subarcs,
    geometry::reduced_heading,
    query::{
        Interval, MAX_QUERY_NODES, QueryArc, check_tolerance, chord_parameter, default_tolerance,
        diff, distance, dot,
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
    /// At a singular offset join this uses a one-sided branch normal;
    /// for a collapsed branch it uses the base start normal.
    pub lateral: f64,
}

#[derive(Clone, Copy)]
struct Candidate {
    s: f64,
    p: Point,
    d: f64,
}

impl Candidate {
    fn new(curve: &impl QueryArc, s: f64, query: Point) -> Result<Self, Error> {
        Self::with_point(s, curve.position_at(s)?, query)
    }

    fn with_point(s: f64, p: Point, query: Point) -> Result<Self, Error> {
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
        let last = Candidate::new(self, l, query)?;
        best = best.better(last);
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
                let left = if a == 0. {
                    first
                } else {
                    Candidate::new(self, a, query)?
                };
                let right = if b == l {
                    last
                } else {
                    Candidate::new(self, b, query)?
                };
                if let Some(next) = project_window(self, query, left, right, tolerance)? {
                    candidate = candidate.better(next);
                } else {
                    converged = false;
                }
            }
            if converged {
                return finish(self, candidate, query);
            }
            best = candidate;
        }
        let root = Interval::with_points(self, 0., l, first.p, last.p)?;
        let tol = projection_tolerance(self, &root, query, best, tolerance);
        let intervals = windows
            .unwrap_or_else(|| vec![(0., l)])
            .into_iter()
            .map(|(a, b)| {
                let p = if a == 0. {
                    first.p
                } else {
                    self.position_at(a)?
                };
                let q = if b == l { last.p } else { self.position_at(b)? };
                Interval::with_points(self, a, b, p, q)
            })
            .collect::<Result<Vec<_>, _>>()?;
        best = bounded_candidate(self, query, best, tol, intervals)?;
        finish(self, best, query)
    }

    pub fn distance_to(&self, point: Point) -> Result<f64, Error> {
        Ok(self.project(point)?.distance)
    }
}

fn projection_tolerance(
    curve: &impl QueryArc,
    root: &Interval,
    query: Point,
    best: Candidate,
    tolerance: f64,
) -> f64 {
    tolerance.max(
        root.bounds.rounding_margin(
            curve
                .length()
                .max(best.d)
                .max(query.x.abs())
                .max(query.y.abs()),
        ) * 4.,
    )
}

fn bounded_candidate(
    curve: &impl QueryArc,
    query: Point,
    mut best: Candidate,
    tol: f64,
    intervals: impl IntoIterator<Item = Interval>,
) -> Result<Candidate, Error> {
    let mut queue = BinaryHeap::new();
    for interval in intervals {
        best = best.better(Candidate::with_point(interval.a, interval.p, query)?);
        best = best.better(Candidate::with_point(interval.b, interval.q, query)?);
        best = improve(curve, &interval, query, best)?;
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
        let (left, right) = node.interval.split(curve)?;
        for interval in [left, right] {
            let lower = interval.point_lower_bound(query);
            if lower >= best.d - tol {
                continue;
            }
            best = improve(curve, &interval, query, best)?;
            if lower < best.d - tol {
                queue.push(Node { interval, lower });
            }
        }
    }
    // Refine the selected stationary parameter without worsening distance.
    let refined = refine(curve, query, best, 0., curve.length())?;
    Ok(if refined.d <= best.d { refined } else { best })
}

fn finish(curve: &impl QueryArc, best: Candidate, query: Point) -> Result<Projection, Error> {
    let (sin, cos) = curve.query_heading(best.s)?.sin_cos();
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
    curve: &impl QueryArc,
    query: Point,
    c: Candidate,
) -> Result<(f64, f64, f64), Error> {
    let (sin, cos) = curve.query_heading(c.s)?.sin_cos();
    let r = diff(c.p, query);
    Ok((
        dot(r, Point::new(cos, sin)),
        dot(r, Point::new(-sin, cos)),
        curve.query_curvature(c.s)?,
    ))
}

// Upstream's QC2 / standard3 iteration, restricted to a single turn.
fn circle_iter(
    curve: &impl QueryArc,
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
    curve: &impl QueryArc,
    query: Point,
    left: Candidate,
    right: Candidate,
    tolerance: f64,
) -> Result<Option<Candidate>, Error> {
    let (a, b) = (left.s, right.s);
    let eps = tolerance
        .min(1e-12 * curve.length())
        .max(8. * f64::EPSILON * curve.length());
    let (left_t, _, ka) = local_components(curve, query, left)?;
    let (right_t, _, kb) = local_components(curve, query, right)?;
    let left_decreasing = left_t < 0.;
    let right_increasing = right_t > 0.;
    let mut best = left.better(right);
    // A unit-speed clothoid with linear curvature has a strictly
    // convex squared-distance objective whenever K*(d_endpoint+h)<1.
    // Then the endpoint derivative signs classify boundary minima,
    // and at most one interior stationary point needs refinement.
    let k = ka.abs().max(kb.abs());
    if k * (best.d + (b - a)) < 1. - 64. * f64::EPSILON {
        if !left_decreasing {
            return Ok(Some(left));
        }
        if !right_increasing {
            return Ok(Some(right));
        }
        let seed = if left.d <= right.d { left } else { right };
        if let Some(c) = circle_iter(curve, query, seed, a, b, eps)? {
            return Ok(Some(best.better(c)));
        }
    }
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
    curve: &impl QueryArc,
    interval: &Interval,
    query: Point,
    best: Candidate,
) -> Result<Candidate, Error> {
    let t = chord_parameter(query, interval.p, interval.q);
    if !t.is_finite() {
        return Err(Error::NumericalRange);
    }
    let s = (interval.a + interval.length() * t).clamp(interval.a, interval.b);
    let candidate = if s == interval.a {
        Candidate::with_point(s, interval.p, query)?
    } else if s == interval.b {
        Candidate::with_point(s, interval.q, query)?
    } else {
        Candidate::new(curve, s, query)?
    };
    let candidate = refine(curve, query, candidate, interval.a, interval.b)?;
    Ok(best.better(candidate))
}

/// Osculating-circle refinement of the orthogonality condition, constrained to an
/// interval and accepted only when distance does not increase.
fn refine(
    curve: &impl QueryArc,
    query: Point,
    mut c: Candidate,
    a: f64,
    b: f64,
) -> Result<Candidate, Error> {
    for _ in 0..12 {
        let (f, n, k) = local_components(curve, query, c)?;
        let df = 1. + k * n;
        if !df.is_finite() || df <= 0.0 || !f.is_finite() {
            break;
        }
        let mut delta = circle_step(f, n, k);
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

impl OffsetCurve {
    /// Nearest point on the offset branch. The result uses offset arc
    /// length and the normal of the offset traversal, not base arc length.
    pub fn project(&self, point: Point) -> Result<Projection, Error> {
        self.project_impl(point, default_tolerance(self.length()), false)
    }

    /// Verify the closest distance to the offset branch with an absolute
    /// spatial tolerance, subject to floating-point rounding.
    pub fn project_with_tolerance(
        &self,
        point: Point,
        tolerance: f64,
    ) -> Result<Projection, Error> {
        self.project_impl(point, tolerance, true)
    }

    pub fn distance_to(&self, point: Point) -> Result<f64, Error> {
        Ok(self.project(point)?.distance)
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
        if let Some(c) = self.equivalent_clothoid()? {
            let p = c.project_impl(query, tolerance, verify)?;
            return finish(self, Candidate::new(self, p.s, query)?, query);
        }
        let mut best =
            Candidate::new(self, 0., query)?.better(Candidate::new(self, self.length(), query)?);
        if self.length() == 0. {
            return finish(self, best, query);
        }
        let root = Interval::new(self, 0., self.length())?;
        let tol = projection_tolerance(self, &root, query, best, tolerance);
        // Offset closest_point_internal in upstream Clothoid.cc:
        // bound by tangent triangles, then osculating-circle iteration
        // beginning at the midpoint of each candidate subarc.
        if let Some(arcs) = subarcs(self)? {
            let tree = AabbTree::from_boxes(&arcs.iter().map(|a| a.bounds).collect::<Vec<_>>());
            let eps = tolerance
                .min(1e-12 * self.length())
                .max(8. * f64::EPSILON * self.length());
            tree.visit_nearest(query, |i, _| {
                let arc = arcs[i];
                if arc.point_lower_bound(query) >= best.d - tol {
                    return Ok(best.d);
                }
                let interval = arc.interval;
                best = best
                    .better(Candidate::new(self, interval.a, query)?)
                    .better(Candidate::new(self, interval.b, query)?);
                let seed = Candidate::new(self, interval.midpoint(), query)?;
                if let Some(candidate) =
                    circle_iter(self, query, seed, interval.a, interval.b, eps)?
                {
                    best = best.better(candidate);
                    if !verify {
                        return Ok(best.d);
                    }
                }
                // Boundary minima and difficult iterations fall back to
                // the conservative distance search.
                best = bounded_candidate(self, query, best, tol, [interval])?;
                Ok(best.d)
            })?;
        } else {
            best = bounded_candidate(self, query, best, tol, [root])?;
        }
        finish(self, best, query)
    }
}

impl CompositeOffsetCurve {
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

    pub fn distance_to(&self, point: Point) -> Result<f64, Error> {
        Ok(self.project(point)?.distance)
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
        let boxes = self
            .segments()
            .iter()
            .map(OffsetCurve::bounding_box)
            .collect::<Result<Vec<_>, _>>()?;
        let tree = AabbTree::from_boxes(&boxes);
        let mut best: Option<Projection> = None;
        tree.visit_nearest(point, |i, _| {
            let mut p = self.segments()[i].project_impl(point, tolerance, verify)?;
            p.s = self.global_parameter(i, p.s);
            if best
                .is_none_or(|b| p.distance < b.distance || (p.distance == b.distance && p.s < b.s))
            {
                best = Some(p);
            }
            Ok(best.map_or(f64::INFINITY, |p| p.distance))
        })?;
        best.ok_or(Error::EmptyCurve)
    }
}
