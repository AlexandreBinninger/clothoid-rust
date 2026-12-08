//! Circular biarcs and G¹ biarc splines.
//!
//! The balanced biarc formulation is due to Enrico Bertolazzi and Marco
//! Frego, *A Note on Robust Biarc Computation* (2019),
//! <https://doi.org/10.14733/cadaps.2019.822-835>. The Rust port expresses
//! the construction through the two circular-clothoid special cases.

use crate::{
    ArcLengthCurve, BoundingBox, Clothoid, CompositeCurve, Continuity, CurveSample, Error, Point,
    Pose,
    fit::{ChordFrame, relative_angle},
};

/// Two circular arcs (or straight segments) joined with G¹ continuity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Biarc {
    arcs: [Clothoid; 2],
    length: f64,
}

impl Biarc {
    /// Fit endpoint positions and tangent directions using the balanced
    /// equal-chord construction of Bertolazzi and Frego.
    ///
    /// The adjacent angle lift is also tried near the backward-heading
    /// seam. Degenerate configurations with no finite balanced solution
    /// return `NoConvergence`.
    pub fn fit_g1(start: Pose, end: Pose) -> Result<Self, Error> {
        let frame = ChordFrame::new(start, end)?;
        let primary = frame.phi1 - frame.phi0;
        let mut best: Option<Self> = None;
        for delta in [Some(primary), frame.adjacent_delta()]
            .into_iter()
            .flatten()
        {
            let phi1 = frame.phi0 + delta;
            if let Ok(curve) = balanced(start, end, frame.chord, frame.phi0, phi1)
                && best.is_none_or(|p| curve.length() < p.length())
            {
                best = Some(curve);
            }
        }
        best.ok_or(Error::NoConvergence)
    }

    /// Interpolate three ordered positions with two circular arcs,
    /// using the stationary bending-energy construction of upstream
    /// `Biarc::build_3P`. The middle point is the G¹ join. Near sharp
    /// reversals multiple stationary solutions may exist.
    pub fn fit_three_points(start: Point, middle: Point, end: Point) -> Result<Self, Error> {
        let (la, wa) = crate::constructors::chord(start, middle)?;
        let (lb, wb) = crate::constructors::chord(middle, end)?;
        let turn = relative_angle(wb, wa);
        let turn = if (turn.abs() - std::f64::consts::PI).abs() <= 8. * f64::EPSILON {
            std::f64::consts::PI
        } else {
            turn
        };
        let angle = turn.abs();
        let a = three_point_half_angle(la, lb, angle).ok_or(Error::NoConvergence)?;
        let pose = Pose {
            position: start,
            heading: wa - turn.signum() * a,
        };
        let first = Clothoid::fit_circle_g1(pose, middle)?;
        let second = Clothoid::fit_circle_g1(first.end()?.pose, end)?;
        let length = first.length() + second.length();
        if !length.is_finite() || length <= first.length() {
            return Err(Error::NumericalRange);
        }
        Ok(Self {
            arcs: [first, second],
            length,
        })
    }

    pub fn arcs(&self) -> &[Clothoid; 2] {
        &self.arcs
    }
    pub fn length(&self) -> f64 {
        self.length
    }
    pub fn join_parameter(&self) -> f64 {
        self.arcs[0].length()
    }
    pub fn start(&self) -> Pose {
        self.arcs[0].start()
    }
    pub fn end(&self) -> Result<CurveSample, Error> {
        self.arcs[1].end()
    }
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0. || s > self.length {
            return Err(Error::ParameterOutOfRange);
        }
        if s <= self.join_parameter() {
            self.arcs[0].sample(s)
        } else if s == self.length {
            self.arcs[1].end()
        } else {
            self.arcs[1].sample((s - self.join_parameter()).min(self.arcs[1].length()))
        }
    }
    pub fn as_composite(&self) -> Result<CompositeCurve, Error> {
        CompositeCurve::new(self.arcs, Continuity::G1)
    }
    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        Ok(self.arcs[0]
            .bounding_box()?
            .union(&self.arcs[1].bounding_box()?))
    }
}

impl ArcLengthCurve for Biarc {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
}

// Stationarity equation and derivatives from upstream Biarc.cc and
// Biarc.hxx (copyright 2020 Enrico Bertolazzi and Marco Frego).
// Scaling the two inverse lengths keeps the Halley residual dimensionless.
fn three_point_half_angle(la: f64, lb: f64, omega: f64) -> Option<f64> {
    if omega == 0. {
        return Some(0.);
    }
    let scale = la.max(lb);
    let seed = omega * (la / scale) / (la / scale + lb / scale);
    let scale = la.min(lb);
    let wa = scale / la;
    let wb = scale / lb;
    let g = |x: f64| {
        let (s, c) = x.sin_cos();
        [s + x * c, 2. * c - x * s, -3. * s - x * c]
    };
    let value = |a: f64| {
        let g0 = g(a);
        let g1 = g(omega - a);
        [
            wa * g0[0] - wb * g1[0],
            wa * g0[1] + wb * g1[1],
            wa * g0[2] - wb * g1[2],
        ]
    };
    let mut a = seed;
    for _ in 0..20 {
        let [f, df, ddf] = value(a);
        if f.abs() <= 2e-14 {
            return Some(a);
        }
        let h = df * f / (df * df - 0.5 * f * ddf);
        let next = a - h;
        if !next.is_finite() || next < 0. || next > omega {
            break;
        }
        a = next;
    }
    // Non-monotone near a reversal. Preserve the upstream root
    // preference by choosing the bracket nearest the weighted seed.
    let mut prior = (0., value(0.)[0]);
    let mut roots = Vec::new();
    for i in 1..=128 {
        let x = omega * i as f64 / 128.;
        let f = value(x)[0];
        if f.abs() <= 2e-14 {
            roots.push(x);
        }
        if f.signum() != prior.1.signum() {
            let (mut lo, mut hi, mut flo) = (prior.0, x, prior.1);
            for _ in 0..64 {
                let mid = lo + 0.5 * (hi - lo);
                let fm = value(mid)[0];
                if fm.abs() <= 2e-14 || mid == lo || mid == hi {
                    roots.push(mid);
                    break;
                }
                if fm.signum() == flo.signum() {
                    lo = mid;
                    flo = fm;
                } else {
                    hi = mid;
                }
            }
        }
        prior = (x, f);
    }
    roots
        .into_iter()
        .min_by(|a, b| (a - seed).abs().total_cmp(&(b - seed).abs()))
}

fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        let z = x * x;
        1. - z / 6. + z * z / 120.
    } else {
        x.sin() / x
    }
}

fn balanced(start: Pose, end: Pose, chord: f64, phi0: f64, phi1: f64) -> Result<Biarc, Error> {
    // In the chord frame the join tangent is -(phi0+phi1)/2.
    // Its two equal chord vectors make opposite angles ±beta with
    // the overall chord, so each chord has length D/(2*cos(beta)).
    let beta = 0.25 * (phi0 - phi1);
    let c = beta.cos();
    if c <= 1e-12 {
        return Err(Error::NoConvergence);
    }
    let arm = (0.5 * chord) / c;
    let half0 = -0.25 * (3. * phi0 + phi1);
    let half1 = 0.25 * (phi0 + 3. * phi1);
    let (s0, s1) = (sinc(half0), sinc(half1));
    if s0 <= 1e-12 || s1 <= 1e-12 {
        return Err(Error::NoConvergence);
    }
    let (l0, l1) = (arm / s0, arm / s1);
    let (k0, k1) = (2. * half0.sin() / arm, 2. * half1.sin() / arm);
    let first = Clothoid::circle_arc(start, k0, l0)?;
    let middle = first.end()?;
    let second = Clothoid::circle_arc(middle.pose, k1, l1)?;
    let length = l0 + l1;
    if !length.is_finite() || l0 <= 0. || l1 <= 0. || length <= l0 {
        return Err(Error::NumericalRange);
    }
    let actual = second.end()?;
    let residual = ((actual.pose.position.x - end.position.x) / chord)
        .hypot((actual.pose.position.y - end.position.y) / chord);
    if residual > 1e-10 || relative_angle(actual.pose.heading, end.heading).abs() > 1e-10 {
        return Err(Error::NumericalRange);
    }
    Ok(Biarc {
        arcs: [first, second],
        length,
    })
}

mod variational;
pub use variational::BiarcObjective;

/// A G¹ spline of biarcs, with prescribed, locally estimated or
/// variationally optimized waypoint tangents.
#[derive(Debug, Clone, PartialEq)]
pub struct BiarcSpline {
    curve: CompositeCurve,
    waypoint_s: Vec<f64>,
}

impl BiarcSpline {
    /// Interpolate explicit waypoint positions and tangent directions.
    pub fn from_poses(poses: &[Pose]) -> Result<Self, Error> {
        if poses.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        let mut segments = Vec::with_capacity(2 * (poses.len() - 1));
        for pair in poses.windows(2) {
            segments.extend_from_slice(Biarc::fit_g1(pair[0], pair[1])?.arcs());
        }
        Self::from_segments(segments)
    }

    fn from_segments(segments: Vec<Clothoid>) -> Result<Self, Error> {
        let curve = CompositeCurve::new(segments, Continuity::G1)?;
        let mut waypoint_s = vec![0.];
        waypoint_s.extend(curve.segment_ends().iter().skip(1).step_by(2).copied());
        Ok(Self { curve, waypoint_s })
    }

    /// Interpolate open waypoint positions using length-weighted chord
    /// tangent estimates. Endpoint headings follow their adjacent chords.
    pub fn interpolate(points: &[Point]) -> Result<Self, Error> {
        if points.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        if points.iter().any(|p| !p.is_finite()) {
            return Err(Error::NonFiniteInput);
        }
        let mut chords = Vec::with_capacity(points.len() - 1);
        for pair in points.windows(2) {
            let (dx, dy) = (pair[1].x - pair[0].x, pair[1].y - pair[0].y);
            let length = dx.hypot(dy);
            if length == 0. {
                return Err(Error::CoincidentEndpoints);
            }
            if !length.is_finite() {
                return Err(Error::NumericalRange);
            }
            chords.push((length, dy.atan2(dx)));
        }
        let mut poses = Vec::with_capacity(points.len());
        for (i, &position) in points.iter().enumerate() {
            let heading = if i == 0 {
                chords[0].1
            } else if i == points.len() - 1 {
                chords[i - 1].1
            } else {
                let (a, ta) = chords[i - 1];
                let (b, tb) = chords[i];
                let scale = a.max(b);
                ta + relative_angle(tb, ta) * (a / scale) / (a / scale + b / scale)
            };
            poses.push(Pose { position, heading });
        }
        Self::from_poses(&poses)
    }

    pub fn as_composite(&self) -> &CompositeCurve {
        &self.curve
    }
    pub fn waypoint_parameters(&self) -> &[f64] {
        &self.waypoint_s
    }
    pub fn length(&self) -> f64 {
        self.curve.length()
    }
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.curve.sample(s)
    }
}

impl ArcLengthCurve for BiarcSpline {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
}
