//! Bounded-curvature Dubins paths.
//!
//! Part of the Rust port of Bertolazzi and Frego's Clothoids library.
//! The six path families and normalized length derivatives are those of
//! upstream Dubins.cc (Copyright (c) 2017 Enrico Bertolazzi, BSD-2-Clause,
//! see LICENSE-UPSTREAM). The tangent
//! construction below uses equivalent unit-circle geometry rather than
//! the original polynomial root solver. Related research: Piazza,
//! Bertolazzi and Frego (2024), <https://doi.org/10.3390/a17080350>.

use crate::{
    ArcLengthCurve, BoundingBox, Clothoid, CompositeCurve, Continuity, CurveSample, Error, Pose,
    fit::relative_angle,
};
use std::f64::consts::{PI, TAU};

/// The six forward-only Dubins path families: left, straight and right.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DubinsType {
    LSL,
    RSR,
    LSR,
    RSL,
    LRL,
    RLR,
}

impl DubinsType {
    fn signs(self) -> [f64; 3] {
        match self {
            Self::LSL => [1., 0., 1.],
            Self::RSR => [-1., 0., -1.],
            Self::LSR => [1., 0., -1.],
            Self::RSL => [-1., 0., 1.],
            Self::LRL => [1., -1., 1.],
            Self::RLR => [-1., 1., -1.],
        }
    }
}

#[derive(Clone, Copy)]
struct Candidate {
    kind: DubinsType,
    lengths: [f64; 3],
}

impl Candidate {
    fn length(self) -> f64 {
        self.lengths.iter().sum()
    }
}

struct Frame {
    d: f64,
    alpha: f64,
    beta: f64,
}

fn validate(start: Pose, end: Pose, k: f64) -> Result<(), Error> {
    if !start.is_finite() || !end.is_finite() || !k.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    if k <= 0. {
        return Err(Error::InvalidCurvatureBound);
    }
    Ok(())
}

impl Frame {
    fn new(start: Pose, end: Pose, k: f64) -> Result<Self, Error> {
        validate(start, end, k)?;
        let dx = end.position.x - start.position.x;
        let dy = end.position.y - start.position.y;
        let chord = dx.hypot(dy);
        let d = chord * k;
        if !d.is_finite() || (chord > 0. && d == 0.) {
            return Err(Error::NumericalRange);
        }
        let w = dy.atan2(dx);
        Ok(Self {
            d,
            alpha: relative_angle(start.heading, w),
            beta: relative_angle(end.heading, w),
        })
    }

    fn solve(&self) -> Candidate {
        let (sa, ca) = self.alpha.sin_cos();
        let (sb, cb) = self.beta.sin_cos();
        let mut best = Candidate {
            kind: DubinsType::LSL,
            lengths: [f64::INFINITY, 0., 0.],
        };
        let mut consider = |kind, lengths| {
            let candidate = Candidate { kind, lengths };
            if candidate.length() < best.length() {
                best = candidate;
            }
        };
        // CSC: external tangents of equal-turn circles.
        for (s, kind) in [(1., DubinsType::LSL), (-1., DubinsType::RSR)] {
            let dx = self.d + s * (sa - sb);
            let dy = s * (cb - ca);
            let r = dx.hypot(dy);
            if r == 0. || (r <= 8. * f64::EPSILON && turn(s * (self.beta - self.alpha)) > 1e-8) {
                consider(kind, [turn(s * (self.beta - self.alpha)), r, 0.]);
            } else {
                let h = dy.atan2(dx);
                consider(
                    kind,
                    [turn(s * (h - self.alpha)), r, turn(s * (self.beta - h))],
                );
            }
        }
        // CSC: internal tangent between opposite-turn circles.
        for (s, kind) in [(1., DubinsType::LSR), (-1., DubinsType::RSL)] {
            let dx = self.d + s * (sa + sb);
            let dy = -s * (ca + cb);
            let r = dx.hypot(dy);
            if r < 2. - 16. * f64::EPSILON {
                continue;
            }
            let r = r.max(2.);
            // Stable close to tangency and for large normalized chords.
            let l = r * ((1. - 2. / r) * (1. + 2. / r)).max(0.).sqrt();
            let h = dy.atan2(dx) + (2. * s).atan2(l);
            consider(
                kind,
                [turn(s * (h - self.alpha)), l, turn(s * (h - self.beta))],
            );
        }
        // CCC: the opposite-turn center is one of the two intersections
        // of radius-two circles around the endpoint turning centers.
        for (s, kind) in [(1., DubinsType::LRL), (-1., DubinsType::RLR)] {
            let dx = self.d + s * (sa - sb);
            let dy = s * (cb - ca);
            let r = dx.hypot(dy);
            if r <= 8. * f64::EPSILON || r > 4. + 32. * f64::EPSILON {
                continue;
            }
            let angle = dy.atan2(dx);
            let gamma = (0.25 * r).clamp(0., 1.).acos();
            for direction in [-1., 1.] {
                let h1 = angle + direction * gamma + s * PI / 2.;
                let h2 = angle + PI - direction * gamma + s * PI / 2.;
                consider(
                    kind,
                    [
                        turn(s * (h1 - self.alpha)),
                        turn(-s * (h2 - h1)),
                        turn(s * (self.beta - h2)),
                    ],
                );
            }
        }
        best
    }
}

fn turn(angle: f64) -> f64 {
    let a = angle.rem_euclid(TAU);
    if a <= 8. * f64::EPSILON || TAU - a <= 8. * f64::EPSILON {
        0.
    } else {
        a
    }
}

/// A shortest forward-only G¹ path between two poses subject to a
/// positive maximum absolute curvature. Zero-length members of its
/// three-part family are retained in the segment array.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dubins {
    segments: [Clothoid; 3],
    kind: DubinsType,
    length: f64,
    gradient: [f64; 2],
}

impl Dubins {
    /// Enumerate the six classical Dubins families and choose the shortest.
    pub fn fit(start: Pose, end: Pose, max_curvature: f64) -> Result<Self, Error> {
        let frame = Frame::new(start, end, max_curvature)?;
        let solution = frame.solve();
        let [s0, s1, s2] = solution.kind.signs();
        let [l0, l1, l2] = solution.lengths.map(|l| l / max_curvature);
        let a = Clothoid::circle_arc(start, s0 * max_curvature, l0)?;
        let b = Clothoid::circle_arc(a.end()?.pose, s1 * max_curvature, l1)?;
        let c = Clothoid::circle_arc(b.end()?.pose, s2 * max_curvature, l2)?;
        let length = l0 + l1 + l2;
        let actual = c.end()?.pose;
        let scale = length
            .max((end.position.x - start.position.x).hypot(end.position.y - start.position.y));
        let residual =
            (actual.position.x - end.position.x).hypot(actual.position.y - end.position.y);
        if !length.is_finite()
            || residual > 1e-10 * scale
            || relative_angle(actual.heading, end.heading).abs() > 1e-10
        {
            return Err(Error::NumericalRange);
        }
        let [a0, _, a2] = solution.lengths;
        let gradient = if s1 == 0. {
            [s0 * (a0.cos() - 1.), s2 * (1. - a2.cos())]
        } else {
            let ca = frame.alpha.cos();
            let (_, cb) = frame.beta.sin_cos();
            let sab = (frame.alpha - frame.beta).sin();
            let denominator = 2. * (frame.alpha - frame.beta + s0 * (a0 + a2)).sin();
            if s0 > 0. {
                [
                    (frame.d * ca + sab) / denominator - 1.,
                    1. - (frame.d * cb + sab) / denominator,
                ]
            } else {
                [
                    (frame.d * ca - sab) / denominator + 1.,
                    (sab - frame.d * cb) / denominator - 1.,
                ]
            }
        }
        .map(|g| g / max_curvature);
        Ok(Self {
            segments: [a, b, c],
            kind: solution.kind,
            length,
            gradient,
        })
    }

    /// Upstream range-angle equations for a fixed initial pose and free
    /// final heading. Returns sorted, distinct candidate angles in [0, 2π).
    pub fn range_angles_end(
        start: Pose,
        end: crate::Point,
        max_curvature: f64,
    ) -> Result<Vec<f64>, Error> {
        Frame::new(
            start,
            Pose {
                position: end,
                heading: 0.,
            },
            max_curvature,
        )?;
        crate::dubins_angles::range_angles_end(start, end, max_curvature)
    }

    /// Range-angle equations for a free initial heading and fixed final pose.
    pub fn range_angles_begin(
        start: crate::Point,
        end: Pose,
        max_curvature: f64,
    ) -> Result<Vec<f64>, Error> {
        Frame::new(
            Pose {
                position: start,
                heading: 0.,
            },
            end,
            max_curvature,
        )?;
        crate::dubins_angles::range_angles_begin(start, end, max_curvature)
    }

    pub fn solution_type(&self) -> DubinsType {
        self.kind
    }
    pub fn segments(&self) -> &[Clothoid; 3] {
        &self.segments
    }
    pub fn length(&self) -> f64 {
        self.length
    }
    /// Length derivative with respect to endpoint headings within the
    /// active family. At family switches and degenerate CCC tangencies
    /// the derivative may not exist (or may be non-finite).
    pub fn length_gradient(&self) -> [f64; 2] {
        self.gradient
    }
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0. || s > self.length {
            return Err(Error::ParameterOutOfRange);
        }
        if s == self.length {
            return self
                .segments
                .iter()
                .rev()
                .find(|a| a.length() > 0.)
                .unwrap_or(&self.segments[0])
                .end();
        }
        let mut remaining = s;
        for segment in &self.segments {
            if segment.length() > 0. && remaining <= segment.length() {
                return segment.sample(remaining);
            }
            remaining -= segment.length();
        }
        self.segments[2].end()
    }
    /// Convert to the shared G¹ composite geometry, omitting zero-length
    /// arcs. A completely zero-length path returns `EmptyCurve`.
    pub fn as_composite(&self) -> Result<CompositeCurve, Error> {
        CompositeCurve::new(
            self.segments.into_iter().filter(|a| a.length() > 0.),
            Continuity::G1,
        )
    }
    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        Ok(self.segments[0]
            .bounding_box()?
            .union(&self.segments[1].bounding_box()?)
            .union(&self.segments[2].bounding_box()?))
    }
}

impl ArcLengthCurve for Dubins {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
}

/// A three-point Dubins path with a free tangent at its middle waypoint.
/// The solution is a pair of ordinary Dubins paths sharing that heading.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dubins3p {
    legs: [Dubins; 2],
}

impl Dubins3p {
    /// Search the full periodic middle-angle domain, including geometric
    /// family-feasibility boundaries, then refine sampled local minima.
    /// As with upstream pattern search, this is numerical optimization,
    /// not a proof of the global three-point optimum.
    pub fn fit(
        start: Pose,
        middle: crate::Point,
        end: Pose,
        max_curvature: f64,
    ) -> Result<Self, Error> {
        Self::search(start, middle, end, max_curvature, 360, true)
    }

    /// The upstream one-degree sampling method, without refinement.
    pub fn fit_sampled(
        start: Pose,
        middle: crate::Point,
        end: Pose,
        max_curvature: f64,
    ) -> Result<Self, Error> {
        Self::fit_sampled_with_count(start, middle, end, max_curvature, 360)
    }

    /// Uniform periodic search using a user-specified number of headings.
    pub fn fit_sampled_with_count(
        start: Pose,
        middle: crate::Point,
        end: Pose,
        max_curvature: f64,
        count: usize,
    ) -> Result<Self, Error> {
        if count == 0 || count > crate::query::MAX_QUERY_NODES {
            return Err(Error::InvalidSampleCount);
        }
        Self::search(start, middle, end, max_curvature, count, false)
    }

    /// Sorted union of the range-angle candidates for the two legs.
    pub fn range_angles(
        start: Pose,
        middle: crate::Point,
        end: Pose,
        max_curvature: f64,
    ) -> Result<Vec<f64>, Error> {
        let mut angles = Dubins::range_angles_end(start, middle, max_curvature)?;
        angles.extend(Dubins::range_angles_begin(middle, end, max_curvature)?);
        crate::dubins_angles::normalize(&mut angles);
        Ok(angles)
    }

    /// Upstream ellipse-based geometric candidate search. This alternative
    /// does not certify a global optimum and may have no feasible candidates.
    pub fn fit_ellipse(
        start: Pose,
        middle: crate::Point,
        end: Pose,
        max_curvature: f64,
    ) -> Result<Self, Error> {
        validate(start, end, max_curvature)?;
        if !middle.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let headings = crate::dubins_angles::ellipse_headings(start, middle, end, max_curvature)?;
        let mut best: Option<Self> = None;
        for heading in headings {
            let target = Pose {
                position: middle,
                heading,
            };
            if let (Ok(a), Ok(b)) = (
                Dubins::fit(start, target, max_curvature),
                Dubins::fit(target, end, max_curvature),
            ) {
                let c = Self::from_legs(a, b)?;
                if best.is_none_or(|x| c.length() < x.length()) {
                    best = Some(c);
                }
            }
        }
        best.ok_or(Error::NoConvergence)
    }

    fn from_legs(first: Dubins, second: Dubins) -> Result<Self, Error> {
        let total = first.length() + second.length();
        if !total.is_finite()
            || (first.length() > 0.
                && second.length() > 0.
                && total <= first.length().max(second.length()))
        {
            return Err(Error::NumericalRange);
        }
        Ok(Self {
            legs: [first, second],
        })
    }

    fn search(
        start: Pose,
        middle: crate::Point,
        end: Pose,
        k: f64,
        sample_count: usize,
        refine: bool,
    ) -> Result<Self, Error> {
        validate(start, end, k)?;
        if !middle.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        // Normalize only the two chord frames; no geometry is constructed
        // during the one-dimensional search.
        let middle_pose = Pose {
            position: middle,
            heading: 0.,
        };
        let a = Frame::new(start, middle_pose, k)?;
        let b = Frame::new(middle_pose, end, k)?;
        let wa = (middle.y - start.position.y).atan2(middle.x - start.position.x);
        let wb = (end.position.y - middle.y).atan2(end.position.x - middle.x);
        let cost = |heading: f64| {
            let x = Frame {
                d: a.d,
                alpha: a.alpha,
                beta: relative_angle(heading, wa),
            };
            let y = Frame {
                d: b.d,
                alpha: relative_angle(heading, wb),
                beta: b.beta,
            };
            x.solve().length() + y.solve().length()
        };
        let mut angles: Vec<_> = (0..sample_count)
            .map(|i| TAU * i as f64 / sample_count as f64)
            .collect();
        if refine {
            // Include all tangency/feasibility angles for either leg.
            // Reverse the second leg to express it with a fixed start.
            angles.extend(cut_angles(start, middle, k));
            let reverse = Pose {
                position: end.position,
                heading: end.heading + PI,
            };
            angles.extend(cut_angles(reverse, middle, k).into_iter().map(|x| x + PI));
            angles.extend([start.heading, end.heading, wa, wb]);
            for angle in &mut angles {
                *angle = angle.rem_euclid(TAU);
            }
            angles.sort_by(f64::total_cmp);
            angles.dedup_by(|a, b| (*a - *b).abs() < 1e-13);
        }
        let values: Vec<_> = angles.iter().map(|&angle| cost(angle)).collect();
        let mut best = (f64::INFINITY, 0.);
        for (&angle, &value) in angles.iter().zip(&values) {
            if value < best.0 {
                best = (value, angle);
            }
        }
        if refine {
            let n = angles.len();
            for i in 0..n {
                let j = (i + n - 1) % n;
                let l = (i + 1) % n;
                if values[i] <= values[j]
                    && values[i] <= values[l]
                    && (values[i] < values[j] || values[i] < values[l])
                {
                    let lo = if i == 0 { angles[j] - TAU } else { angles[j] };
                    let hi = if i == n - 1 {
                        angles[l] + TAU
                    } else {
                        angles[l]
                    };
                    let candidate = golden_minimum(&cost, lo, hi);
                    if candidate.0 < best.0 {
                        best = candidate;
                    }
                }
            }
        }
        let middle = Pose {
            position: middle,
            heading: best.1.rem_euclid(TAU),
        };
        let first = Dubins::fit(start, middle, k)?;
        let second = Dubins::fit(middle, end, k)?;
        Self::from_legs(first, second)
    }

    pub fn legs(&self) -> &[Dubins; 2] {
        &self.legs
    }
    pub fn middle_parameter(&self) -> f64 {
        self.legs[0].length()
    }
    pub fn middle_heading(&self) -> f64 {
        self.legs[1].segments()[0].start().heading
    }
    pub fn length(&self) -> f64 {
        self.legs[0].length() + self.legs[1].length()
    }
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0. || s > self.length() {
            return Err(Error::ParameterOutOfRange);
        }
        if s <= self.middle_parameter()
            && (self.middle_parameter() > 0. || self.legs[1].length() == 0.)
        {
            self.legs[0].sample(s)
        } else if s == self.length() {
            self.legs[1].sample(self.legs[1].length())
        } else {
            self.legs[1].sample((s - self.middle_parameter()).min(self.legs[1].length()))
        }
    }
    pub fn as_composite(&self) -> Result<CompositeCurve, Error> {
        CompositeCurve::new(
            self.legs
                .iter()
                .flat_map(|l| l.segments().iter().copied())
                .filter(|a| a.length() > 0.),
            Continuity::G1,
        )
    }
    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        Ok(self.legs[0]
            .bounding_box()?
            .union(&self.legs[1].bounding_box()?))
    }
}

impl ArcLengthCurve for Dubins3p {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
}

// Angles where circle tangents appear/disappear or an outer arc becomes
// zero. These are the geometric counterparts of the range-angle
// polynomial equations in the upstream pattern-search implementation.
fn cut_angles(start: Pose, end: crate::Point, k: f64) -> Vec<f64> {
    let (sin, cos) = start.heading.sin_cos();
    let x = (end.x - start.position.x) * k;
    let y = (end.y - start.position.y) * k;
    let mut angles = Vec::new();
    let mut cosine_roots = |phase: f64, value: f64| {
        if value.abs() <= 1. + 16. * f64::EPSILON {
            let d = value.clamp(-1., 1.).acos();
            angles.extend([phase + d, phase - d]);
        }
    };
    for s in [1., -1.] {
        let vx = x + s * sin;
        let vy = y - s * cos;
        let r = vx.hypot(vy);
        if r > 0. && r.is_finite() {
            let phase = (-vx).atan2(vy);
            // A variable end-circle center is v + t N(theta).
            for (t, target) in [(s, 4.), (-s, 2.), (s, 0.)] {
                if (r - 1.).abs() <= target + 1e-12 && target <= r + 1. + 1e-12 {
                    cosine_roots(phase, (target * target - r * r - 1.) / (2. * t * r));
                }
            }
            // End exactly on the tangent line leaving the initial circle.
            cosine_roots(phase, -s / r);
        }
        // The initial arc is zero when its starting ray is tangent to
        // the final circle.
        cosine_roots(start.heading, 1. - (-x * sin + y * cos) / s);
    }
    angles
}

fn golden_minimum(cost: &impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> (f64, f64) {
    const R: f64 = 0.6180339887498949;
    let mut a = hi - R * (hi - lo);
    let mut b = lo + R * (hi - lo);
    let mut fa = cost(a);
    let mut fb = cost(b);
    for _ in 0..64 {
        if hi - lo <= 1e-10 {
            break;
        }
        if fa <= fb {
            hi = b;
            b = a;
            fb = fa;
            a = hi - R * (hi - lo);
            fa = cost(a);
        } else {
            lo = a;
            a = b;
            fa = fb;
            b = lo + R * (hi - lo);
            fb = cost(b);
        }
    }
    if fa <= fb { (fa, a) } else { (fb, b) }
}
