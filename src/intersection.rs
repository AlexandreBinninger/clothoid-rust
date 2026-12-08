//! Upstream triangle traversal adapted from Clothoid.cc.
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.
//!
//! Isolated curve intersections using upstream tangent-triangle bounds, with
//! analytic line/circle special cases. Reference research:
//! Bertolazzi, Bevilacqua and Frego (2020),
//! <https://doi.org/10.1016/j.matcom.2019.10.001>.

use crate::{
    AabbTree, Clothoid, CompositeCurve, CompositeOffsetCurve, Error, OffsetCurve, Point,
    bounding_triangle::subarcs,
    geometry::{linear_speed_inverse, reduced_heading},
    query::{
        Interval, MAX_QUERY_NODES, QueryArc, check_tolerance, chord_parameter, chord_point, cross,
        default_tolerance, diff, distance, dot,
    },
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// An isolated contact, with arc-length parameters on the two curves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Intersection {
    pub s: f64,
    pub other_s: f64,
    /// Midpoint of the two evaluated contact positions.
    pub point: Point,
    /// Euclidean residual between the two evaluated positions.
    pub residual: f64,
}

fn contact(a: &impl QueryArc, b: &impl QueryArc, s: f64, t: f64) -> Result<Intersection, Error> {
    Ok(contact_with_residual(a, b, s, t)?.0)
}

fn contact_with_residual(
    a: &impl QueryArc,
    b: &impl QueryArc,
    s: f64,
    t: f64,
) -> Result<(Intersection, Point), Error> {
    let p = a.position_at(s)?;
    let q = b.position_at(t)?;
    let f = diff(p, q);
    let residual = f.x.hypot(f.y);
    if !residual.is_finite() {
        return Err(Error::NumericalRange);
    }
    Ok((
        Intersection {
            s,
            other_s: t,
            point: Point::new(0.5 * p.x + 0.5 * q.x, 0.5 * p.y + 0.5 * q.y),
            residual,
        },
        f,
    ))
}

impl Clothoid {
    /// Find isolated contacts using a length-scaled spatial tolerance.
    pub fn intersections(&self, other: &Self) -> Result<Vec<Intersection>, Error> {
        self.intersections_with_tolerance(
            other,
            default_tolerance(self.length().max(other.length())),
        )
    }

    /// Find isolated contacts within a positive spatial tolerance
    /// (plus floating-point rounding). Closely spaced tangential
    /// contacts can merge at the numerical resolution of the search.
    /// Detected overlapping arcs return `NonIsolatedIntersection`;
    /// difficult or unresolved configurations may return `QueryLimit`.
    pub fn intersections_with_tolerance(
        &self,
        other: &Self,
        tolerance: f64,
    ) -> Result<Vec<Intersection>, Error> {
        check_tolerance(tolerance)?;
        let a_box = self.bounding_box()?;
        let b_box = other.bounding_box()?;
        let scale = self.length().max(other.length()).max(tolerance);
        let tol = tolerance.max(4. * a_box.union(&b_box).rounding_margin(scale));
        if !a_box.padded(tol).intersects(&b_box) {
            return Ok(Vec::new());
        }
        if self.length() > 0.0
            && other.length() > 0.0
            && (self == other
                || self.reversed().is_ok_and(|r| r == *other)
                || shared_spiral(self, other, a_box.union(&b_box).rounding_margin(scale) * 4.)?)
        {
            return Err(Error::NonIsolatedIntersection);
        }
        let line_a = self.initial_curvature() == 0.0 && self.curvature_rate() == 0.0;
        let line_b = other.initial_curvature() == 0.0 && other.curvature_rate() == 0.0;
        let mut hits = if line_a && line_b {
            line_line(self, other, tol)?
        } else if line_a {
            line_curve(self, other, tol)?
        } else if line_b {
            let mut hits = line_curve(other, self, tol)?;
            for h in &mut hits {
                std::mem::swap(&mut h.s, &mut h.other_s);
            }
            hits
        } else if let (Some(a), Some(b)) = (Circle::of(self)?, Circle::of(other)?) {
            circle_circle(self, other, a, b, tol)?
        } else {
            subdivide(self, other, tol, scale)?
        };
        // Preserve different parameter pairs at repeated visits to the
        // same geometric point. Merge only contacts close in both.
        dedup(&mut hits, 8. * tol);
        Ok(hits)
    }
}

/// Same noncircular spiral, possibly trimmed and/or reversed. Its
/// linear curvature law determines the relative parameter shift.
fn shared_spiral(a: &Clothoid, b: &Clothoid, tol: f64) -> Result<bool, Error> {
    Ok(shared_spiral_oriented(a, b, tol, 1.)? || shared_spiral_oriented(a, b, tol, -1.)?)
}

fn shared_spiral_oriented(a: &Clothoid, b: &Clothoid, tol: f64, sign: f64) -> Result<bool, Error> {
    let dk = a.curvature_rate();
    if dk == 0.0 || dk != b.curvature_rate() {
        return Ok(false);
    }
    let shift = (sign * b.initial_curvature() - a.initial_curvature()) / dk;
    if !shift.is_finite() {
        return Ok(false);
    }
    let last = shift + sign * b.length();
    let lo = shift.min(last).max(0.);
    let hi = shift.max(last).min(a.length());
    if hi - lo <= tol {
        return Ok(false);
    }
    let s = lo + 0.5 * (hi - lo);
    let t = (sign * (s - shift)).clamp(0., b.length());
    if distance(a.position_at(s)?, b.position_at(t)?) <= tol {
        let u = tangent(a, s)?;
        let v = tangent(b, t)?;
        return Ok((1. - sign * dot(u, v)).abs() <= 1e-12 && cross(u, v).abs() <= 1e-10);
    }
    Ok(false)
}

fn tangent(curve: &impl QueryArc, s: f64) -> Result<Point, Error> {
    let (sin, cos) = curve.query_heading(s)?.sin_cos();
    Ok(Point::new(cos, sin))
}

fn line_line(a: &Clothoid, b: &Clothoid, tol: f64) -> Result<Vec<Intersection>, Error> {
    let p = a.start().position;
    let q = b.start().position;
    let u = tangent(a, 0.)?;
    let v = tangent(b, 0.)?;
    let w = diff(q, p);
    let det = cross(u, v);
    let aligned =
        cross(w, u).abs() <= tol && cross(diff(b.position_at(b.length())?, p), u).abs() <= tol;
    if det != 0.0 && (det.abs() > 64. * f64::EPSILON || !aligned) {
        let s = cross(w, v) / det;
        let t = cross(w, u) / det;
        if s >= -tol && s <= a.length() + tol && t >= -tol && t <= b.length() + tol {
            let h = contact(a, b, s.clamp(0., a.length()), t.clamp(0., b.length()))?;
            if h.residual <= tol {
                return Ok(vec![h]);
            }
        }
        return Ok(Vec::new());
    }
    if !aligned {
        return Ok(Vec::new());
    }
    let t0 = dot(w, u);
    let t1 = dot(diff(b.position_at(b.length())?, p), u);
    let lo = t0.min(t1).max(0.);
    let hi = t0.max(t1).min(a.length());
    if hi < lo - tol {
        return Ok(Vec::new());
    }
    if hi - lo > tol {
        return Err(Error::NonIsolatedIntersection);
    }
    let s = (0.5 * lo + 0.5 * hi).clamp(0., a.length());
    let t = dot(diff(a.position_at(s)?, q), v).clamp(0., b.length());
    let h = contact(a, b, s, t)?;
    Ok(if h.residual <= tol {
        vec![h]
    } else {
        Vec::new()
    })
}

/// Split into monotone signed-line-distance intervals by enumerating
/// all tangent directions parallel to the line. Unlike bounding boxes,
/// intersections must retain every winding, not only extremal turns.
fn line_breaks(arc: &impl QueryArc, angle: f64) -> Result<Vec<f64>, Error> {
    // Parallel tangents (including reversed offsets) cross the same
    // headings modulo pi as their base clothoid.
    let curve = arc.base_geometry();
    let length = curve.length();
    let mut cuts = vec![0., length];
    let dk = curve.curvature_rate();
    let inflection = -curve.initial_curvature() / dk;
    let split = dk != 0. && inflection > 0. && inflection < length;
    let ranges = if split {
        cuts.push(inflection);
        [(0., inflection), (inflection, length)]
    } else {
        [(0., length), (length, length)]
    };
    for (a, b) in ranges {
        if b <= a {
            continue;
        }
        let k0 = curve.curvature_at(a)?;
        let k1 = curve.curvature_at(b)?;
        let turn = (0.5 * k0.abs() + 0.5 * k1.abs()) * (b - a);
        if !turn.is_finite() {
            return Err(Error::NumericalRange);
        }
        if turn == 0. {
            continue;
        }
        if turn / PI > MAX_QUERY_NODES as f64 {
            return Err(Error::QueryLimit);
        }
        let dir = if k0.abs() >= k1.abs() {
            k0.signum()
        } else {
            k1.signum()
        };
        let start = reduced_heading(curve, a)?;
        let mut change = (dir * (angle - start)).rem_euclid(PI);
        while change < turn {
            if change > 0. {
                let t = linear_speed_inverse(k0.abs(), k1.abs(), change / turn);
                let s = a + (b - a) * t;
                if s > a && s < b {
                    cuts.push(s);
                }
            }
            if cuts.len() > MAX_QUERY_NODES {
                return Err(Error::QueryLimit);
            }
            change += PI;
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|a, b| *a == *b);
    cuts.into_iter().map(|s| arc.parameter_at_base(s)).collect()
}

fn line_curve(
    line: &Clothoid,
    curve: &impl QueryArc,
    tol: f64,
) -> Result<Vec<Intersection>, Error> {
    let p = line.start().position;
    let u = tangent(line, 0.)?;
    let f = |s: f64| -> Result<f64, Error> {
        let value = cross(u, diff(curve.position_at(s)?, p));
        if !value.is_finite() {
            Err(Error::NumericalRange)
        } else {
            Ok(value)
        }
    };
    let cuts = line_breaks(curve, u.y.atan2(u.x))?;
    let values = cuts.iter().map(|&s| f(s)).collect::<Result<Vec<_>, _>>()?;
    let mut candidates = Vec::new();
    for (i, (&s, &value)) in cuts.iter().zip(&values).enumerate() {
        // A near-zero extremum with sign-changing neighboring intervals
        // would otherwise create a spurious third contact between two roots.
        let bracketed = i > 0
            && i + 1 < values.len()
            && (values[i - 1].signum() != value.signum()
                || values[i + 1].signum() != value.signum());
        if value == 0.0 || (value.abs() <= tol && !bracketed) {
            candidates.push(s);
        }
    }
    for (pair, ys) in cuts.windows(2).zip(values.windows(2)) {
        let (mut lo, mut hi, mut flo) = (pair[0], pair[1], ys[0]);
        let fhi = ys[1];
        if flo == 0. || fhi == 0. || flo.signum() == fhi.signum() {
            continue;
        }
        for _ in 0..64 {
            let mid = lo + 0.5 * (hi - lo);
            if mid == lo || mid == hi {
                break;
            }
            let fm = f(mid)?;
            if fm == 0. {
                lo = mid;
                hi = mid;
                break;
            }
            if fm.signum() == flo.signum() {
                lo = mid;
                flo = fm;
            } else {
                hi = mid;
            }
        }
        candidates.push(lo + 0.5 * (hi - lo));
    }
    let mut hits = Vec::new();
    for t in candidates {
        let q = curve.position_at(t)?;
        let s = dot(diff(q, p), u);
        if s >= -tol && s <= line.length() + tol {
            let h = contact(line, curve, s.clamp(0., line.length()), t)?;
            if h.residual <= tol {
                hits.push(h);
            }
        }
    }
    Ok(hits)
}

#[derive(Clone, Copy)]
struct Circle {
    center: Point,
    radius: f64,
    k: f64,
}
impl Circle {
    fn of(curve: &Clothoid) -> Result<Option<Self>, Error> {
        let k = curve.initial_curvature();
        if k == 0. || curve.curvature_rate() != 0. || (k * curve.length()).abs() < 1e-5 {
            return Ok(None);
        }
        let u = tangent(curve, 0.)?;
        let p = curve.start().position;
        let center = Point::new(p.x - u.y / k, p.y + u.x / k);
        let radius = k.abs().recip();
        if !center.is_finite() || !radius.is_finite() || center == p {
            return Ok(None);
        }
        Ok(Some(Self { center, radius, k }))
    }

    fn parameters(self, curve: &Clothoid, p: Point, tol: f64) -> Result<Vec<f64>, Error> {
        let radial = diff(p, self.center);
        let theta = radial.y.atan2(radial.x) + self.k.signum() * FRAC_PI_2;
        let start = reduced_heading(curve, 0.)?;
        let turn = (self.k.signum() * (theta - start)).rem_euclid(TAU);
        let period = TAU / self.k.abs();
        let mut s = turn / self.k.abs();
        if s > period - tol && distance(p, curve.start().position) <= tol {
            s = 0.;
        }
        let mut result = Vec::new();
        if s <= curve.length() + tol
            && (curve.length() + tol - s).max(0.) / period > MAX_QUERY_NODES as f64
        {
            return Err(Error::QueryLimit);
        }
        while s <= curve.length() + tol {
            let t = s.clamp(0., curve.length());
            if distance(curve.position_at(t)?, p) <= tol {
                result.push(t);
            }
            if result.len() > MAX_QUERY_NODES || !period.is_finite() {
                break;
            }
            let next = s + period;
            if next <= s {
                return Err(Error::QueryLimit);
            }
            s = next;
        }
        Ok(result)
    }
}

fn circle_circle(
    a: &Clothoid,
    b: &Clothoid,
    ca: Circle,
    cb: Circle,
    tol: f64,
) -> Result<Vec<Intersection>, Error> {
    let v = diff(cb.center, ca.center);
    let d = v.x.hypot(v.y);
    let scale = ca.radius.max(cb.radius).max(d);
    if !scale.is_finite() {
        return Err(Error::NumericalRange);
    }
    let rounding = 64.
        * f64::EPSILON
        * scale
            .max(ca.center.x.abs())
            .max(ca.center.y.abs())
            .max(cb.center.x.abs())
            .max(cb.center.y.abs());
    if d <= rounding && (ca.radius - cb.radius).abs() <= rounding {
        return same_circle(a, b, ca, cb, tol);
    }
    if d == 0. {
        return Ok(Vec::new());
    }
    // Normalize length quantities to avoid squaring large radii.
    let (r1, r2, dd) = (ca.radius / scale, cb.radius / scale, d / scale);
    let eps = tol / scale;
    if dd > r1 + r2 + eps || dd < (r1 - r2).abs() - eps {
        return Ok(Vec::new());
    }
    let along = (dd * dd + (r1 - r2) * (r1 + r2)) / (2. * dd);
    let height = ((r1 - along) * (r1 + along)).max(0.).sqrt();
    let ux = v.x / d;
    let uy = v.y / d;
    let center = Point::new(
        (ux * (along * scale)).mul_add(1., ca.center.x),
        (uy * (along * scale)).mul_add(1., ca.center.y),
    );
    let mut hits = Vec::new();
    for sign in [1., -1.] {
        if sign < 0. && height == 0. {
            continue;
        }
        let p = Point::new(
            (-uy).mul_add(sign * height * scale, center.x),
            ux.mul_add(sign * height * scale, center.y),
        );
        let sa = ca.parameters(a, p, tol)?;
        let sb = cb.parameters(b, p, tol)?;
        if sa.len().saturating_mul(sb.len()) > MAX_QUERY_NODES {
            return Err(Error::QueryLimit);
        }
        for &s in &sa {
            for &t in &sb {
                let h = contact(a, b, s, t)?;
                if h.residual <= tol {
                    hits.push(h);
                }
            }
        }
    }
    Ok(hits)
}

fn same_circle(
    a: &Clothoid,
    b: &Clothoid,
    ca: Circle,
    cb: Circle,
    tol: f64,
) -> Result<Vec<Intersection>, Error> {
    if (a.length() * ca.k).abs() >= TAU || (b.length() * cb.k).abs() >= TAU {
        return Err(Error::NonIsolatedIntersection);
    }
    let mut hits = Vec::new();
    for (left, right, c, swap) in [(a, b, cb, false), (b, a, ca, true)] {
        for s in [0., 0.5 * left.length(), left.length()] {
            let p = left.position_at(s)?;
            for t in c.parameters(right, p, tol)? {
                let left_interior = s > tol && s < left.length() - tol;
                let right_interior = t > tol && t < right.length() - tol;
                if left_interior || right_interior {
                    return Err(Error::NonIsolatedIntersection);
                }
                let h = if swap {
                    contact(a, b, t, s)?
                } else {
                    contact(a, b, s, t)?
                };
                if h.residual <= tol {
                    hits.push(h);
                }
            }
        }
    }
    Ok(hits)
}

/// Closest pair of chord parameters, including a chord crossing.
fn closest_chords(a: &Interval, b: &Interval) -> (f64, f64, f64) {
    let va = diff(a.q, a.p);
    let vb = diff(b.q, b.p);
    let la = va.x.hypot(va.y);
    let lb = vb.x.hypot(vb.y);
    if la > 0. && lb > 0. {
        let u = Point::new(va.x / la, va.y / la);
        let v = Point::new(vb.x / lb, vb.y / lb);
        let det = cross(u, v);
        if det != 0. {
            let w = diff(b.p, a.p);
            let t = cross(w, v) / det / la;
            let s = cross(w, u) / det / lb;
            if (0. ..=1.).contains(&t) && (0. ..=1.).contains(&s) {
                return (t, s, 0.);
            }
        }
    }
    let candidates = [
        (0., chord_parameter(a.p, b.p, b.q)),
        (1., chord_parameter(a.q, b.p, b.q)),
        (chord_parameter(b.p, a.p, a.q), 0.),
        (chord_parameter(b.q, a.p, a.q), 1.),
    ];
    candidates
        .into_iter()
        .map(|(s, t)| {
            (
                s,
                t,
                distance(chord_point(a.p, a.q, s), chord_point(b.p, b.q, t)),
            )
        })
        .min_by(|x, y| x.2.total_cmp(&y.2))
        .unwrap_or((0., 0., 0.))
}

fn subdivide(
    a: &impl QueryArc,
    b: &impl QueryArc,
    tol: f64,
    scale: f64,
) -> Result<Vec<Intersection>, Error> {
    let mut stack = if let (Some(left), Some(right)) = (subarcs(a)?, subarcs(b)?) {
        let lt = AabbTree::from_boxes(&left.iter().map(|s| s.bounds).collect::<Vec<_>>());
        let rt = AabbTree::from_boxes(&right.iter().map(|s| s.bounds).collect::<Vec<_>>());
        let mut candidates = Vec::new();
        lt.visit_overlaps(&rt, tol, |i, j| {
            if left[i].overlaps(right[j], tol) {
                if candidates.len() >= MAX_QUERY_NODES {
                    return Err(Error::QueryLimit);
                }
                candidates.push((left[i].interval, right[j].interval));
            }
            Ok(())
        })?;
        candidates
    } else {
        vec![(
            Interval::new(a, 0., a.length())?,
            Interval::new(b, 0., b.length())?,
        )]
    };
    let mut ordinary = Vec::new();
    let mut tangent_hits = Vec::new();
    let resolution = (tol.sqrt() * scale.sqrt()).max(tol);
    // A cone can contain a unique true zero, but a merely close pair
    // at a subdivision boundary is not evidence of that zero.
    let root_tol = (64. * f64::EPSILON * scale).max(tol * 1e-4);
    let mut count = 0;
    while let Some((ia, ib)) = stack.pop() {
        count += 1;
        if count > MAX_QUERY_NODES {
            return Err(Error::QueryLimit);
        }
        if !ia.bounds.padded(tol).intersects(&ib.bounds) {
            continue;
        }
        let (s, t, chord_distance) = closest_chords(&ia, &ib);
        if chord_distance > ia.deviation + ib.deviation + tol {
            continue;
        }
        // Upstream's two-parameter Newton iteration starts at the
        // midpoint of each bounding triangle's arc-length interval.
        let mut h = refine_pair(a, b, &ia, &ib, ia.midpoint(), ib.midpoint())?;
        if h.residual > root_tol {
            let alternative = refine_pair(
                a,
                b,
                &ia,
                &ib,
                ia.a + ia.length() * s,
                ib.a + ib.length() * t,
            )?;
            if alternative.residual < h.residual {
                h = alternative;
            }
        }
        let angle = cross(tangent(a, ia.midpoint())?, tangent(b, ib.midpoint())?)
            .abs()
            .min(1.)
            .asin();
        let cone = 0.5 * (ia.max_curvature * ia.length() + ib.max_curvature * ib.length());
        // A transverse cone condition implies at most one intersection
        // in the parameter rectangle; then a valid Newton root resolves it.
        let unique = angle > cone + 1e-8;
        if h.residual <= root_tol && unique {
            ordinary.push(h);
            continue;
        }
        if h.residual <= tol && ia.length().max(ib.length()) <= resolution {
            tangent_hits.push(h);
            continue;
        }
        if ia.length().max(ib.length()) <= 0.125 * tol {
            if h.residual <= tol {
                tangent_hits.push(h);
            } else if chord_distance <= ia.deviation + ib.deviation {
                return Err(Error::QueryLimit);
            }
            continue;
        }
        if ia.length() >= ib.length() {
            let (l, r) = ia.split(a)?;
            stack.push((r, ib));
            stack.push((l, ib));
        } else {
            let (l, r) = ib.split(b)?;
            stack.push((ia, r));
            stack.push((ia, l));
        }
    }
    // Tangencies are spatially ill-conditioned: coalesce contacts within
    // a sqrt(tolerance*length) parameter neighborhood.
    let merge = 8. * resolution;
    let mut remote = Vec::new();
    for h in ordinary {
        if tangent_hits
            .iter()
            .any(|p| (p.s - h.s).abs() <= merge && (p.other_s - h.other_s).abs() <= merge)
        {
            tangent_hits.push(h);
        } else {
            remote.push(h);
        }
    }
    dedup(&mut tangent_hits, merge);
    remote.extend(tangent_hits);
    Ok(remote)
}

fn refine_pair(
    a: &impl QueryArc,
    b: &impl QueryArc,
    ia: &Interval,
    ib: &Interval,
    mut s: f64,
    mut t: f64,
) -> Result<Intersection, Error> {
    s = s.clamp(ia.a, ia.b);
    t = t.clamp(ib.a, ib.b);
    let (mut h, mut f) = contact_with_residual(a, b, s, t)?;
    for _ in 0..20 {
        if h.residual == 0. {
            break;
        }
        let u = tangent(a, s)?;
        let v = tangent(b, t)?;
        let det = cross(u, v);
        let (ds, dt) = if det.abs() > 1e-12 {
            (-cross(f, v) / det, -cross(f, u) / det)
        } else {
            (-0.5 * dot(f, u), 0.5 * dot(f, v))
        };
        if !ds.is_finite() || !dt.is_finite() {
            break;
        }
        let mut step = 1.;
        let mut accepted = None;
        for _ in 0..10 {
            let ns = (s + step * ds).clamp(ia.a, ia.b);
            let nt = (t + step * dt).clamp(ib.a, ib.b);
            if ns == s && nt == t {
                break;
            }
            let (next, residual) = contact_with_residual(a, b, ns, nt)?;
            if next.residual < h.residual {
                accepted = Some((next, residual));
                break;
            }
            step *= 0.5;
        }
        let Some((next, residual)) = accepted else {
            break;
        };
        s = next.s;
        t = next.other_s;
        h = next;
        f = residual;
    }
    Ok(h)
}

fn dedup(hits: &mut Vec<Intersection>, tolerance: f64) {
    hits.sort_by(|a, b| {
        a.s.total_cmp(&b.s)
            .then_with(|| a.other_s.total_cmp(&b.other_s))
    });
    let mut unique: Vec<Intersection> = Vec::with_capacity(hits.len());
    for h in hits.drain(..) {
        let mut matched = false;
        for p in unique.iter_mut().rev() {
            if h.s - p.s > tolerance {
                break;
            }
            if (h.s - p.s).abs() <= tolerance && (h.other_s - p.other_s).abs() <= tolerance {
                if h.residual < p.residual {
                    *p = h;
                }
                matched = true;
                break;
            }
        }
        if !matched {
            unique.push(h);
        }
    }
    unique.sort_by(|a, b| {
        a.s.total_cmp(&b.s)
            .then_with(|| a.other_s.total_cmp(&b.other_s))
    });
    *hits = unique;
}

impl CompositeCurve {
    pub fn intersections(&self, other: &Self) -> Result<Vec<Intersection>, Error> {
        self.intersections_with_tolerance(
            other,
            default_tolerance(self.length().max(other.length())),
        )
    }

    pub fn intersections_with_tolerance(
        &self,
        other: &Self,
        tolerance: f64,
    ) -> Result<Vec<Intersection>, Error> {
        check_tolerance(tolerance)?;
        let left = self.spatial_index()?;
        let right = other.spatial_index()?;
        // The narrow phase also has a floating-point allowance. Use a
        // conservative global upper bound on this allowance so the tree
        // never prunes a pair that the narrow phase would accept.
        let bounds = self.bounding_box()?.union(&other.bounding_box()?);
        let margin = tolerance
            .max(4.0 * bounds.rounding_margin(self.length().max(other.length()).max(tolerance)));
        let mut hits = Vec::new();
        left.visit_overlaps(right, margin, |i, j| {
            let a = &self.segments()[i];
            let b = &other.segments()[j];
            for mut h in a.intersections_with_tolerance(b, tolerance)? {
                h.s = self.global_parameter(i, h.s);
                h.other_s = other.global_parameter(j, h.other_s);
                hits.push(h);
            }
            Ok(())
        })?;
        dedup(&mut hits, 8. * tolerance);
        Ok(hits)
    }
}

impl OffsetCurve {
    /// Find isolated intersections between offset branches. Both reported
    /// parameters are arc lengths on the respective offset curves.
    /// Use a zero offset for intersections against a base clothoid.
    pub fn intersections(&self, other: &Self) -> Result<Vec<Intersection>, Error> {
        self.intersections_with_tolerance(
            other,
            default_tolerance(self.length().max(other.length())),
        )
    }

    pub fn intersections_with_tolerance(
        &self,
        other: &Self,
        tolerance: f64,
    ) -> Result<Vec<Intersection>, Error> {
        check_tolerance(tolerance)?;
        let a_box = self.bounding_box()?;
        let b_box = other.bounding_box()?;
        let scale = self.length().max(other.length()).max(tolerance);
        let roundoff = 4. * a_box.union(&b_box).rounding_margin(scale);
        let tol = tolerance.max(roundoff);
        if !a_box.padded(tol).intersects(&b_box) {
            return Ok(Vec::new());
        }
        if self.length() > 0. && other.length() > 0. && self == other {
            return Err(Error::NonIsolatedIntersection);
        }
        for sign in [1., -1.] {
            if self.distance() == sign * other.distance()
                && shared_spiral_oriented(self.base(), other.base(), roundoff, sign)?
            {
                return Err(Error::NonIsolatedIntersection);
            }
        }
        // Exact line/circle offsets are represented by ordinary clothoids.
        // Keep the existing analytical special cases for these primitives.
        let a = self.equivalent_clothoid()?;
        let b = other.equivalent_clothoid()?;
        let is_line = |c: &Clothoid| c.initial_curvature() == 0. && c.curvature_rate() == 0.;
        let hits = match (a, b) {
            (Some(a), Some(b)) => a.intersections_with_tolerance(&b, tol)?,
            (Some(a), _) if is_line(&a) => line_curve(&a, other, tol)?,
            (_, Some(b)) if is_line(&b) => {
                let mut hits = line_curve(&b, self, tol)?;
                for h in &mut hits {
                    std::mem::swap(&mut h.s, &mut h.other_s);
                }
                hits
            }
            _ => subdivide(self, other, tol, scale)?,
        };
        // Evaluate the original offsets even for the equivalent-arc
        // special cases, so the returned residual matches their positions.
        let mut result = Vec::with_capacity(hits.len());
        for h in hits {
            let actual = contact(self, other, h.s, h.other_s)?;
            if actual.residual <= tol {
                result.push(actual);
            }
        }
        dedup(&mut result, 8. * tol);
        Ok(result)
    }
}

impl CompositeOffsetCurve {
    pub fn intersections(&self, other: &Self) -> Result<Vec<Intersection>, Error> {
        self.intersections_with_tolerance(
            other,
            default_tolerance(self.length().max(other.length())),
        )
    }
    pub fn intersections_with_tolerance(
        &self,
        other: &Self,
        tolerance: f64,
    ) -> Result<Vec<Intersection>, Error> {
        check_tolerance(tolerance)?;
        let boxes = |c: &Self| {
            c.segments()
                .iter()
                .map(OffsetCurve::bounding_box)
                .collect::<Result<Vec<_>, _>>()
        };
        let left = AabbTree::from_boxes(&boxes(self)?);
        let right = AabbTree::from_boxes(&boxes(other)?);
        let bounds = left
            .bounding_box()
            .ok_or(Error::EmptyCurve)?
            .union(&right.bounding_box().ok_or(Error::EmptyCurve)?);
        let margin = tolerance
            .max(4. * bounds.rounding_margin(self.length().max(other.length()).max(tolerance)));
        let mut hits = Vec::new();
        left.visit_overlaps(&right, margin, |i, j| {
            for mut h in
                self.segments()[i].intersections_with_tolerance(&other.segments()[j], tolerance)?
            {
                h.s = self.global_parameter(i, h.s);
                h.other_s = other.global_parameter(j, h.other_s);
                hits.push(h);
            }
            Ok(())
        })?;
        dedup(&mut hits, 8. * tolerance);
        Ok(hits)
    }
}

// Boolean collision includes coincident intervals, unlike the isolated
// intersection API. Keep numerical/query-limit failures distinguishable.
macro_rules! collision_predicate {
    ($curve:ty) => {
        impl $curve {
            /// Whether these curves touch or overlap, including non-isolated contacts.
            /// Uses the default length-scaled spatial tolerance.
            pub fn collides(&self, other: &Self) -> Result<bool, Error> {
                self.collides_with_tolerance(
                    other,
                    default_tolerance(self.length().max(other.length())),
                )
            }

            /// Boolean collision with an explicit positive spatial tolerance.
            /// Unresolved numerical configurations remain errors, not false.
            pub fn collides_with_tolerance(
                &self,
                other: &Self,
                tolerance: f64,
            ) -> Result<bool, Error> {
                match self.intersections_with_tolerance(other, tolerance) {
                    Ok(hits) => Ok(!hits.is_empty()),
                    Err(Error::NonIsolatedIntersection) => Ok(true),
                    Err(e) => Err(e),
                }
            }
        }
    };
}
collision_predicate!(Clothoid);

collision_predicate!(OffsetCurve);

impl CompositeCurve {
    /// Whether the lists touch or overlap, stopping after a confirmed pair.
    pub fn collides(&self, other: &Self) -> Result<bool, Error> {
        self.collides_with_tolerance(other, default_tolerance(self.length().max(other.length())))
    }
    /// Boolean collision with an explicit positive spatial tolerance.
    pub fn collides_with_tolerance(&self, other: &Self, tolerance: f64) -> Result<bool, Error> {
        check_tolerance(tolerance)?;
        let left = self.spatial_index()?;
        let right = other.spatial_index()?;
        let bounds = self.bounding_box()?.union(&other.bounding_box()?);
        let margin = tolerance
            .max(4. * bounds.rounding_margin(self.length().max(other.length()).max(tolerance)));
        left.visit_overlaps_until(right, margin, |i, j| {
            self.segments()[i].collides_with_tolerance(&other.segments()[j], tolerance)
        })
    }
}

impl CompositeOffsetCurve {
    /// Whether the offset lists touch or overlap, stopping after a confirmed pair.
    pub fn collides(&self, other: &Self) -> Result<bool, Error> {
        self.collides_with_tolerance(other, default_tolerance(self.length().max(other.length())))
    }
    /// Boolean collision with an explicit positive spatial tolerance.
    pub fn collides_with_tolerance(&self, other: &Self, tolerance: f64) -> Result<bool, Error> {
        check_tolerance(tolerance)?;
        let tree = |c: &Self| -> Result<AabbTree, Error> {
            Ok(AabbTree::from_boxes(
                &c.segments()
                    .iter()
                    .map(OffsetCurve::bounding_box)
                    .collect::<Result<Vec<_>, _>>()?,
            ))
        };
        let (left, right) = (tree(self)?, tree(other)?);
        let bounds = left
            .bounding_box()
            .ok_or(Error::EmptyCurve)?
            .union(&right.bounding_box().ok_or(Error::EmptyCurve)?);
        let margin = tolerance
            .max(4. * bounds.rounding_margin(self.length().max(other.length()).max(tolerance)));
        left.visit_overlaps_until(&right, margin, |i, j| {
            self.segments()[i].collides_with_tolerance(&other.segments()[j], tolerance)
        })
    }
}
