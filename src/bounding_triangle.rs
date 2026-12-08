//! Tangent-triangle broad phase from the original Clothoids library
//! (Clothoid.cc, bb_triangles_internal_ISO, revision dafdc29a).
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.
//!
//! Reference: Bertolazzi, Bevilacqua and Frego, Efficient intersection
//! between splines of clothoids (2020), DOI 10.1016/j.matcom.2019.10.001.

use crate::{
    BoundingBox, Error, Point,
    geometry::linear_speed_inverse,
    query::{
        Interval, MAX_QUERY_NODES, QueryArc, chord_parameter, chord_point, cross, diff, distance,
        dot,
    },
};
use std::f64::consts::PI;

const MAX_ANGLE: f64 = PI / 18.;

#[derive(Clone, Copy)]
pub(crate) struct Subarc {
    pub interval: Interval,
    pub bounds: BoundingBox,
    vertices: Option<[Point; 3]>,
    padding: f64,
}

impl Subarc {
    fn new(curve: &impl QueryArc, a: f64, b: f64) -> Result<Self, Error> {
        let interval = Interval::new(curve, a, b)?;
        Self::from_interval(
            curve,
            interval,
            curve.query_heading(a)?,
            curve.query_heading(b)?,
        )
    }

    fn from_interval(
        curve: &impl QueryArc,
        interval: Interval,
        theta0: f64,
        theta1: f64,
    ) -> Result<Self, Error> {
        let mut subarc = Self {
            interval,
            bounds: interval.bounds,
            vertices: None,
            padding: 0.,
        };
        let (s0, c0) = theta0.sin_cos();
        let (s1, c1) = theta1.sin_cos();
        let u = Point::new(c0, s0);
        let v = Point::new(c1, s1);
        let determinant = cross(u, v);
        // As in upstream, avoid a poorly conditioned tangent intersection
        // below one degree. Our existing chord envelope is conservative
        // even at zero angle and with roundoff.
        if determinant.abs() <= (PI / 180.).sin() {
            return Ok(subarc);
        }
        let alpha = cross(diff(interval.q, interval.p), v) / determinant;
        let vertex = Point::new(
            c0.mul_add(alpha, interval.p.x),
            s0.mul_add(alpha, interval.p.y),
        );
        if !vertex.is_finite() || alpha < 0. || alpha > 2. * interval.length() {
            return Ok(subarc);
        }
        let mut bounds = BoundingBox::between(interval.p, interval.q);
        bounds.include(vertex);
        // The tangent intersection amplifies endpoint roundoff by at
        // most 1/sin(1 degree); include a conservative allowance.
        let padding = 128. * (bounds.rounding_margin(curve.length()) + curve.query_margin());
        subarc.vertices = Some([interval.p, vertex, interval.q]);
        subarc.padding = padding;
        subarc.bounds = bounds.padded(padding);
        Ok(subarc)
    }

    /// Lower bound for point-to-subarc distance using its padded triangle.
    pub fn point_lower_bound(self, query: Point) -> f64 {
        let chord_bound = self.interval.point_lower_bound(query);
        let Some(vertices) = self.vertices else {
            return chord_bound;
        };
        let orientation = cross(
            diff(vertices[1], vertices[0]),
            diff(vertices[2], vertices[0]),
        );
        if orientation == 0. || !orientation.is_finite() {
            return chord_bound;
        }
        let mut inside = true;
        let mut min_edge = f64::INFINITY;
        for i in 0..3 {
            let a = vertices[i];
            let b = vertices[(i + 1) % 3];
            if orientation.signum() * cross(diff(b, a), diff(query, a)) < 0. {
                inside = false;
            }
            min_edge = min_edge.min(distance(
                query,
                chord_point(a, b, chord_parameter(query, a, b)),
            ));
        }
        let triangle_bound = if inside {
            0.
        } else {
            (min_edge - self.padding).max(0.)
        };
        chord_bound.max(triangle_bound)
    }

    /// Separating-axis test, including the numerical padding of both
    /// triangles. Small-angle chord-envelope subarcs use their boxes only.
    pub fn overlaps(self, other: Self, tolerance: f64) -> bool {
        let (Some(a), Some(b)) = (self.vertices, other.vertices) else {
            return true;
        };
        let margin = tolerance + self.padding + other.padding;
        for vertices in [a, b] {
            for i in 0..3 {
                let edge = diff(vertices[(i + 1) % 3], vertices[i]);
                let len = edge.x.hypot(edge.y);
                if len == 0. || !len.is_finite() {
                    continue;
                }
                let axis = Point::new(-edge.y / len, edge.x / len);
                let extents = |triangle: [Point; 3]| {
                    let [x, y, z] = triangle.map(|p| dot(diff(p, a[0]), axis));
                    (x.min(y).min(z), x.max(y).max(z))
                };
                let (alo, ahi) = extents(a);
                let (blo, bhi) = extents(b);
                if ahi + margin < blo || bhi + margin < alo {
                    return false;
                }
            }
        }
        true
    }
}

/// Split at an inflection, then partition the monotone-heading pieces
/// into intervals with a heading change of at most ten degrees.
/// Unlike the upstream step estimate, invert the linear-curvature
/// integral directly so the requested angle bound is respected.
pub(crate) fn subarcs(curve: &impl QueryArc) -> Result<Option<Vec<Subarc>>, Error> {
    // A constant-orientation offset branch tangent differs from the base tangent by a
    // constant 0 or pi, so the base heading cuts apply to both curves.
    let base = curve.base_geometry();
    let l = base.length();
    let flex = -base.initial_curvature() / base.curvature_rate();
    let cuts = if flex > 0. && flex < l {
        [0., flex, l]
    } else {
        [0., l, l]
    };
    let mut arcs = Vec::new();
    let mut previous: Option<(f64, Point, f64)> = None;
    for cut in cuts.windows(2) {
        let [a, b] = [cut[0], cut[1]];
        if a == b {
            continue;
        }
        let k0 = base.curvature_at(a)?.abs();
        let k1 = base.curvature_at(b)?.abs();
        let turn = (0.5 * k0 + 0.5 * k1) * (b - a);
        let n = (turn / MAX_ANGLE).ceil().max(1.);
        if !n.is_finite() || n > (MAX_QUERY_NODES - arcs.len()) as f64 {
            return Ok(None);
        }
        let n = n as usize;
        let mut start = a;
        for i in 1..=n {
            let end = if i == n {
                b
            } else {
                let f = linear_speed_inverse(k0, k1, i as f64 / n as f64);
                (b - a).mul_add(f, a)
            };
            if end <= start {
                return Ok(None);
            }
            let lo = curve.parameter_at_base(start)?;
            let hi = curve.parameter_at_base(end)?;
            if hi <= lo {
                return Ok(None);
            }
            let (p, theta0) = match previous {
                Some((s, p, theta)) if s == lo => (p, theta),
                _ => (curve.position_at(lo)?, curve.query_heading(lo)?),
            };
            let q = curve.position_at(hi)?;
            let theta1 = curve.query_heading(hi)?;
            let interval = Interval::with_points(curve, lo, hi, p, q)?;
            arcs.push(Subarc::from_interval(curve, interval, theta0, theta1)?);
            previous = Some((hi, q, theta1));
            start = end;
        }
    }
    if arcs.is_empty() {
        arcs.push(Subarc::new(curve, 0., curve.length())?);
    }
    Ok(Some(arcs))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Clothoid, Pose};

    #[test]
    fn tangent_triangles_enclose_sampled_subarcs() {
        for (k, dk, length) in [
            (0., 0.8, 7.),
            (-0.9, 0.8, 8.),
            (-3., -0.4, 9.),
            (1e-8, 1e-9, 1.),
        ] {
            let c = Clothoid::new(Pose::new(0.3, -0.5, 0.2), k, dk, length).unwrap();
            check(&c);
        }
        for (k, dk, length, d) in [
            (-0.2, 0.3, 5., 0.3),
            (0.6, 0.15, 3., 2.),
            (-0.6, -0.15, 3., -2.),
        ] {
            let c = Clothoid::new(Pose::new(0.3, -0.5, 0.2), k, dk, length).unwrap();
            check(&c.offset(d).unwrap());
        }
    }

    fn check(c: &impl QueryArc) {
        let arcs = subarcs(c).unwrap().unwrap();
        assert_eq!(arcs[0].interval.a, 0.);
        assert_eq!(arcs.last().unwrap().interval.b, c.length());
        for arc in arcs {
            for i in 0..=20 {
                let s = if i == 20 {
                    arc.interval.b
                } else {
                    arc.interval.a + arc.interval.length() * i as f64 / 20.
                };
                let p = c.position_at(s).unwrap();
                assert!(arc.bounds.contains(p), "{s}: {p:?}");
                assert!(arc.point_lower_bound(p) <= 1e-12 * c.length().max(1.));
                if let Some(vertices) = arc.vertices {
                    // Every sampled point is on the interior side of
                    // each edge, within the construction's padding.
                    let orientation = cross(
                        diff(vertices[1], vertices[0]),
                        diff(vertices[2], vertices[0]),
                    )
                    .signum();
                    for j in 0..3 {
                        let edge = diff(vertices[(j + 1) % 3], vertices[j]);
                        assert!(
                            orientation * cross(edge, diff(p, vertices[j]))
                                >= -arc.padding * edge.x.hypot(edge.y)
                        );
                    }
                }
            }
        }
    }
}
