//! Curvature-continuous interpolation through planar waypoints.
//!
//! The single-clothoid-per-interval formulation follows the research of
//! Enrico Bertolazzi and Marco Frego, *Interpolating clothoid splines with
//! curvature continuity* (2018), <https://doi.org/10.1002/mma.4700>.
//! This Rust implementation solves the continuity equations with
//! Fresnel-based analytic derivatives and a banded Newton method.

use crate::{
    Clothoid, CompositeCurve, Continuity, CurveSample, Error, Point, Pose,
    fit::{CurvatureJet, g1_curvature_jet, relative_angle},
    fit_g2,
};

mod smoothing;
mod variational;
pub use smoothing::SmoothingResult;
pub use variational::SplineObjective;

/// Endpoint conditions for a waypoint-interpolating clothoid spline.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SplineBoundary {
    /// Zero curvature at the two open endpoints.
    Natural,
    /// Prescribed signed curvatures at the two open endpoints.
    Curvature {
        start_curvature: f64,
        end_curvature: f64,
    },
    /// Prescribed tangent directions at the two open endpoints (radians).
    Clamped {
        start_heading: f64,
        end_heading: f64,
    },
    /// Close the spline with matching position, tangent and curvature.
    /// The input may include or omit a duplicate final copy of its first point.
    Periodic,
}

/// Which construction was used to obtain a G² spline.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplineMethod {
    /// One clothoid per waypoint interval, with globally solved knot headings.
    SingleClothoid,
    /// Three-clothoid G² Hermite connections between prescribed or estimated states.
    Hermite,
}

/// A G²-continuous clothoid spline interpolating an ordered set of waypoints.
///
/// For ordinary data the solver finds the tangent headings globally so
/// each waypoint interval needs only one clothoid. Boundary-condition
/// interpolation can fall back to a local three-clothoid Hermite
/// construction. Variational interpolation instead retains the
/// single-clothoid family and minimizes a specified local objective.
/// Convergence and global optimality are not guaranteed.
#[derive(Debug, Clone, PartialEq)]
pub struct ClothoidSpline {
    curve: CompositeCurve,
    waypoint_s: Vec<f64>,
    method: SplineMethod,
}

impl ClothoidSpline {
    /// Fit an open spline through the points with zero endpoint curvature.
    pub fn interpolate(points: &[Point]) -> Result<Self, Error> {
        Self::interpolate_with_boundary(points, SplineBoundary::Natural)
    }

    /// Fit an open spline with prescribed endpoint headings.
    pub fn interpolate_clamped(
        points: &[Point],
        start_heading: f64,
        end_heading: f64,
    ) -> Result<Self, Error> {
        Self::interpolate_with_boundary(
            points,
            SplineBoundary::Clamped {
                start_heading,
                end_heading,
            },
        )
    }

    /// Fit an open spline with prescribed endpoint curvatures and free headings.
    pub fn interpolate_with_curvatures(
        points: &[Point],
        start_curvature: f64,
        end_curvature: f64,
    ) -> Result<Self, Error> {
        Self::interpolate_with_boundary(
            points,
            SplineBoundary::Curvature {
                start_curvature,
                end_curvature,
            },
        )
    }

    /// Fit a G² spline with prescribed heading and curvature at both endpoints.
    ///
    /// Like upstream ClothoidList::build_G2, solve the clamped spline first
    /// and replace its outer intervals by G² Hermite connections. A two-point
    /// input uses one Hermite connection directly.
    pub fn interpolate_with_endpoint_states(
        points: &[Point],
        start_heading: f64,
        start_curvature: f64,
        end_heading: f64,
        end_curvature: f64,
    ) -> Result<Self, Error> {
        if !start_curvature.is_finite() || !end_curvature.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if points.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        let start = CurveSample {
            pose: Pose {
                position: points[0],
                heading: start_heading,
            },
            curvature: start_curvature,
        };
        let end = CurveSample {
            pose: Pose {
                position: points[points.len() - 1],
                heading: end_heading,
            },
            curvature: end_curvature,
        };
        if points.len() == 2 {
            return Self::from_samples(&[start, end]);
        }
        let base = Self::interpolate_clamped(points, start_heading, end_heading)?;
        let mut segments = Vec::new();
        let mut indices = Vec::new();
        let first_end = base.waypoint_s[1];
        let last_start = base.waypoint_s[points.len() - 2];
        segments.extend_from_slice(fit_g2(start, base.sample(first_end)?)?.segments());
        indices.push(segments.len() - 1);
        for pair in base.waypoint_s[1..points.len() - 1].windows(2) {
            let (left, _) = base.curve.locate(pair[0])?;
            let (right, _) = base.curve.locate(pair[1])?;
            segments.extend_from_slice(&base.segments()[left + 1..=right]);
            indices.push(segments.len() - 1);
        }
        segments.extend_from_slice(fit_g2(base.sample(last_start)?, end)?.segments());
        indices.push(segments.len() - 1);
        Self::assemble(segments, &indices, SplineMethod::Hermite)
    }

    /// Fit a closed G² spline. At least three distinct consecutive input
    /// points are required; repeating the first point at the end is optional.
    pub fn interpolate_periodic(points: &[Point]) -> Result<Self, Error> {
        Self::interpolate_with_boundary(points, SplineBoundary::Periodic)
    }

    /// Fit a spline with the requested endpoint conditions.
    pub fn interpolate_with_boundary(
        points: &[Point],
        boundary: SplineBoundary,
    ) -> Result<Self, Error> {
        let closed = boundary == SplineBoundary::Periodic;
        let points = if closed && points.len() > 1 && points.first() == points.last() {
            &points[..points.len() - 1]
        } else {
            points
        };
        let problem = Problem::new(points, boundary)?;
        let initial = problem.initial_headings();
        if let Ok(headings) = problem.solve(initial.clone())
            && let Ok(spline) = problem.build(&headings)
        {
            return Ok(spline);
        }

        // If the restricted single-arc family cannot satisfy the data,
        // preserve G² continuity using the more flexible Hermite family.
        let mut states = problem.estimated_states(&initial)?;
        if closed {
            states.push(states[0]);
        }
        let spline = Self::from_samples(&states)?;
        if closed && !spline.curve.is_closed(Continuity::G2)? {
            return Err(Error::NoConvergence);
        }
        Ok(spline)
    }

    /// Interpolate explicit waypoint position, tangent and curvature data.
    ///
    /// This uses the three-clothoid G² Hermite solver for each interval.
    /// Repeated adjacent positions are invalid. To close a spline, append
    /// an identical copy of the first state at the end.
    pub fn from_samples(samples: &[CurveSample]) -> Result<Self, Error> {
        if samples.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        for sample in samples {
            if !sample.pose.is_finite() || !sample.curvature.is_finite() {
                return Err(Error::NonFiniteInput);
            }
        }
        if samples
            .windows(2)
            .any(|pair| pair[0].pose.position == pair[1].pose.position)
        {
            return Err(Error::CoincidentEndpoints);
        }

        let mut segments = Vec::with_capacity(3 * (samples.len() - 1));
        let mut waypoint_indices = Vec::with_capacity(samples.len() - 1);
        let mut current = samples[0];
        for &target in &samples[1..] {
            // Propagate the actual endpoint to make each stored join exact.
            let arc = fit_g2(current, target)?;
            segments.extend_from_slice(arc.segments());
            waypoint_indices.push(segments.len() - 1);
            current = arc.end()?;
        }
        Self::assemble(segments, &waypoint_indices, SplineMethod::Hermite)
    }

    fn assemble(
        segments: Vec<Clothoid>,
        waypoint_indices: &[usize],
        method: SplineMethod,
    ) -> Result<Self, Error> {
        let curve = CompositeCurve::new(segments, Continuity::G2)?;
        let mut waypoint_s = Vec::with_capacity(waypoint_indices.len() + 1);
        waypoint_s.push(0.0);
        waypoint_s.extend(waypoint_indices.iter().map(|&i| curve.segment_ends()[i]));
        Ok(Self {
            curve,
            waypoint_s,
            method,
        })
    }

    pub fn method(&self) -> SplineMethod {
        self.method
    }

    pub fn as_composite(&self) -> &CompositeCurve {
        &self.curve
    }

    pub fn into_composite(self) -> CompositeCurve {
        self.curve
    }

    pub fn segments(&self) -> &[Clothoid] {
        self.curve.segments()
    }

    /// Global arc lengths of the input waypoints, including the closing
    /// copy of the initial point for periodic splines.
    pub fn waypoint_parameters(&self) -> &[f64] {
        &self.waypoint_s
    }

    pub fn length(&self) -> f64 {
        self.curve.length()
    }

    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.curve.sample(s)
    }

    pub fn start(&self) -> CurveSample {
        self.curve.start()
    }

    pub fn end(&self) -> Result<CurveSample, Error> {
        self.curve.end()
    }
    /// Translate the spline while preserving waypoint parameters.
    pub fn translated(&self, dx: f64, dy: f64) -> Result<Self, Error> {
        self.with_transformed_curve(self.curve.translated(dx, dy)?)
    }

    /// Rotate about a fixed point, retaining the spline's waypoint structure.
    pub fn rotated(&self, angle: f64, center: Point) -> Result<Self, Error> {
        self.with_transformed_curve(self.curve.rotated(angle, center)?)
    }

    /// Uniformly scale the spline and its arc-length waypoint parameters.
    pub fn scaled(&self, factor: f64, center: Point) -> Result<Self, Error> {
        self.with_transformed_curve(self.curve.scaled(factor, center)?)
    }

    fn with_transformed_curve(&self, curve: CompositeCurve) -> Result<Self, Error> {
        let mut waypoint_s = Vec::with_capacity(self.waypoint_s.len());
        waypoint_s.push(0.);
        for &s in &self.waypoint_s[1..] {
            let (i, _) = self.curve.locate(s)?;
            waypoint_s.push(curve.segment_ends()[i]);
        }
        Ok(Self {
            curve,
            waypoint_s,
            method: self.method,
        })
    }

    pub fn bounding_box(&self) -> Result<crate::BoundingBox, Error> {
        self.curve.bounding_box()
    }
    pub fn project(&self, p: Point) -> Result<crate::Projection, Error> {
        self.curve.project(p)
    }
    pub fn offset(&self, d: f64) -> Result<crate::CompositeOffsetCurve, Error> {
        self.curve.offset(d)
    }
    pub fn trimmed(&self, start: f64, end: f64) -> Result<CompositeCurve, Error> {
        self.curve.trimmed(start, end)
    }
    pub fn intersections(&self, other: &Self) -> Result<Vec<crate::Intersection>, Error> {
        self.curve.intersections(&other.curve)
    }
}

#[derive(Clone, Copy)]
struct Chord {
    length: f64,
    direction: f64,
}

struct Problem<'a> {
    points: &'a [Point],
    chords: Vec<Chord>,
    boundary: SplineBoundary,
    closed: bool,
}

const RESIDUAL_TOL: f64 = 3e-12;

impl<'a> Problem<'a> {
    fn new(points: &'a [Point], boundary: SplineBoundary) -> Result<Self, Error> {
        let closed = boundary == SplineBoundary::Periodic;
        if points.len() < if closed { 3 } else { 2 } {
            return Err(Error::InsufficientPoints);
        }
        if points.iter().any(|p| !p.is_finite()) {
            return Err(Error::NonFiniteInput);
        }
        if let SplineBoundary::Clamped {
            start_heading,
            end_heading,
        } = boundary
            && (!start_heading.is_finite() || !end_heading.is_finite())
        {
            return Err(Error::NonFiniteInput);
        }
        if let SplineBoundary::Curvature {
            start_curvature,
            end_curvature,
        } = boundary
            && (!start_curvature.is_finite() || !end_curvature.is_finite())
        {
            return Err(Error::NonFiniteInput);
        }
        let count = points.len() - usize::from(!closed);
        let mut chords = Vec::with_capacity(count);
        for i in 0..count {
            let j = (i + 1) % points.len();
            let dx = points[j].x - points[i].x;
            let dy = points[j].y - points[i].y;
            let length = dx.hypot(dy);
            if length == 0.0 {
                return Err(Error::CoincidentEndpoints);
            }
            if !length.is_finite() {
                return Err(Error::NumericalRange);
            }
            chords.push(Chord {
                length,
                direction: dy.atan2(dx),
            });
        }
        Ok(Self {
            points,
            chords,
            boundary,
            closed,
        })
    }

    fn adjacent(&self, knot: usize) -> (Chord, Chord) {
        let n = self.chords.len();
        (self.chords[(knot + n - 1) % n], self.chords[knot % n])
    }

    fn endpoint_curvatures(&self) -> Option<(f64, f64)> {
        match self.boundary {
            SplineBoundary::Natural => Some((0., 0.)),
            SplineBoundary::Curvature {
                start_curvature,
                end_curvature,
            } => Some((start_curvature, end_curvature)),
            _ => None,
        }
    }

    fn initial_headings(&self) -> Vec<f64> {
        let n = self.points.len();
        let mut theta = vec![0.0; n];
        let start = usize::from(!self.closed);
        let end = n - start;
        for (i, angle) in theta.iter_mut().enumerate().take(end).skip(start) {
            let (before, after) = self.adjacent(i);
            let turn = relative_angle(after.direction, before.direction);
            // Weight by chord length without risking overflow of their sum.
            let scale = before.length.max(after.length);
            let fraction = (before.length / scale) / (before.length / scale + after.length / scale);
            *angle = before.direction + fraction * turn;
        }
        if !self.closed {
            let first = self.chords[0].direction;
            let last = self.chords[self.chords.len() - 1].direction;
            if n == 2 {
                theta[0] = first;
                theta[1] = first;
            } else {
                // Small-angle zero-endpoint-curvature boundary guess.
                theta[0] = first - 0.5 * relative_angle(theta[1], first);
                theta[n - 1] = last - 0.5 * relative_angle(theta[n - 2], last);
            }
            if let Some((start, end)) = self.endpoint_curvatures() {
                theta[0] -= 0.25 * start * self.chords[0].length;
                theta[n - 1] += 0.25 * end * self.chords[n - 2].length;
            }
            if let SplineBoundary::Clamped {
                start_heading,
                end_heading,
            } = self.boundary
            {
                theta[0] = start_heading;
                theta[n - 1] = end_heading;
            }
        }
        theta
    }

    fn unknowns(&self) -> (usize, usize) {
        if matches!(self.boundary, SplineBoundary::Clamped { .. }) {
            (1, self.points.len() - 2)
        } else {
            (0, self.points.len())
        }
    }

    fn system(&self, theta: &[f64]) -> Result<System, Error> {
        let n = self.points.len();
        let (offset, count) = self.unknowns();
        let mut jets = Vec::with_capacity(self.chords.len());
        for (i, chord) in self.chords.iter().enumerate() {
            jets.push(g1_curvature_jet(
                theta[i],
                theta[(i + 1) % n],
                chord.direction,
            )?);
        }
        let mut sys = System::new(count);
        for r in 0..count {
            let i = r + offset;
            if !self.closed && i == 0 {
                sys.residual[r] = jets[0].kappa[0]
                    - self.endpoint_curvatures().unwrap().0 * self.chords[0].length;
                sys.diag[r] = jets[0].jac[0][0];
                sys.upper[r] = jets[0].jac[0][1];
            } else if !self.closed && i == n - 1 {
                let jet = &jets[i - 1];
                sys.residual[r] = jet.kappa[1]
                    - self.endpoint_curvatures().unwrap().1 * self.chords[i - 1].length;
                sys.lower[r] = jet.jac[1][0];
                sys.diag[r] = jet.jac[1][1];
            } else {
                let prev = (i + jets.len() - 1) % jets.len();
                let next = i % jets.len();
                let (before, after) = self.adjacent(i);
                let scale = before.length.min(after.length);
                let wl = scale / before.length;
                let wr = scale / after.length;
                let (left, right) = (&jets[prev], &jets[next]);
                // Each jet is scaled by its own chord. Normalize the
                // curvature jump by the smaller adjacent chord.
                sys.residual[r] = wl * left.kappa[1] - wr * right.kappa[0];
                sys.lower[r] = wl * left.jac[1][0];
                sys.diag[r] = wl * left.jac[1][1] - wr * right.jac[0][0];
                sys.upper[r] = -wr * right.jac[0][1];
            }
        }
        if sys.residual.iter().any(|x| !x.is_finite()) {
            return Err(Error::NumericalRange);
        }
        Ok(sys)
    }

    fn solve(&self, theta: Vec<f64>) -> Result<Vec<f64>, Error> {
        self.solve_with_tolerance(theta, RESIDUAL_TOL)
    }

    fn solve_with_tolerance(&self, mut theta: Vec<f64>, tolerance: f64) -> Result<Vec<f64>, Error> {
        let (offset, count) = self.unknowns();
        if count == 0 {
            return Ok(theta);
        }
        let mut sys = self.system(&theta)?;
        for _ in 0..48 {
            if sys.norm() <= tolerance {
                return Ok(theta);
            }
            let rhs: Vec<_> = sys.residual.iter().map(|&f| -f).collect();
            let direction = sys.solve(&rhs, self.closed).ok_or(Error::NoConvergence)?;
            let scale = direction
                .iter()
                .fold(1.0_f64, |scale, x| scale.max(x.abs()));
            let mut step = scale.recip();
            let mut accepted = None;
            for _ in 0..18 {
                let mut next_theta = theta.clone();
                for (angle, delta) in next_theta[offset..offset + count]
                    .iter_mut()
                    .zip(&direction)
                {
                    *angle += step * delta;
                }
                if let Ok(next) = self.system(&next_theta)
                    && next.norm() < sys.norm()
                {
                    accepted = Some((next_theta, next));
                    break;
                }
                step *= 0.5;
            }
            let (next_theta, next) = accepted.ok_or(Error::NoConvergence)?;
            theta = next_theta;
            sys = next;
        }
        Err(Error::NoConvergence)
    }

    fn build(&self, headings: &[f64]) -> Result<ClothoidSpline, Error> {
        let n = self.points.len();
        let mut segments = Vec::with_capacity(self.chords.len());
        let mut start_heading = headings[0];
        for i in 0..self.chords.len() {
            let j = (i + 1) % n;
            let segment = Clothoid::fit_g1(
                Pose {
                    position: self.points[i],
                    heading: start_heading,
                },
                Pose {
                    position: self.points[j],
                    heading: headings[j],
                },
            )?;
            // Keep the unwrapped heading continuous across internal joins.
            start_heading = segment.heading_at(segment.length())?;
            segments.push(segment);
        }
        let indices: Vec<_> = (0..segments.len()).collect();
        let spline = ClothoidSpline::assemble(segments, &indices, SplineMethod::SingleClothoid)?;
        if self.closed && !spline.curve.is_closed(Continuity::G2)? {
            return Err(Error::NoConvergence);
        }
        if let Some((start, end)) = self.endpoint_curvatures()
            && ((spline.start().curvature - start).abs() * self.chords[0].length > 1e-10
                || (spline.end()?.curvature - end).abs()
                    * self.chords[self.chords.len() - 1].length
                    > 1e-10)
        {
            return Err(Error::NoConvergence);
        }
        Ok(spline)
    }

    fn estimated_states(&self, headings: &[f64]) -> Result<Vec<CurveSample>, Error> {
        let n = self.points.len();
        let mut states = Vec::with_capacity(n);
        for (i, &heading) in headings.iter().enumerate() {
            let kappa = if self.closed || (i > 0 && i < n - 1) {
                let (before, after) = self.adjacent(i);
                let turn = relative_angle(after.direction, before.direction);
                let scale = before.length.max(after.length);
                (2.0 * turn / (before.length / scale + after.length / scale)) / scale
            } else if let Some((start, end)) = self.endpoint_curvatures() {
                if i == 0 { start } else { end }
            } else {
                // For clamped endpoints, use the nearest G¹ segment's
                // curvature when available, otherwise a zero estimate.
                let edge = if i == 0 { 0 } else { self.chords.len() - 1 };
                let chord = self.chords[edge];
                let jet: Result<CurvatureJet, _> =
                    g1_curvature_jet(headings[edge], headings[edge + 1], chord.direction);
                jet.map(|j| j.kappa[usize::from(i != 0)] / chord.length)
                    .unwrap_or(0.0)
            };
            if !kappa.is_finite() {
                return Err(Error::NumericalRange);
            }
            states.push(CurveSample {
                pose: Pose {
                    position: self.points[i],
                    heading,
                },
                curvature: kappa,
            });
        }
        Ok(states)
    }
}

/// A tridiagonal Jacobian, with optional cyclic corner entries in
/// lower[0] and upper[n-1] for periodic boundary conditions.
struct System {
    lower: Vec<f64>,
    diag: Vec<f64>,
    upper: Vec<f64>,
    residual: Vec<f64>,
}

impl System {
    fn new(n: usize) -> Self {
        Self {
            lower: vec![0.0; n],
            diag: vec![0.0; n],
            upper: vec![0.0; n],
            residual: vec![0.0; n],
        }
    }

    fn norm(&self) -> f64 {
        self.residual
            .iter()
            .fold(0.0_f64, |norm, x| norm.max(x.abs()))
    }

    fn solve(&self, rhs: &[f64], periodic: bool) -> Option<Vec<f64>> {
        let mut solution = tridiagonal(&self.lower, &self.diag, &self.upper, rhs)?;
        if !periodic {
            return Some(solution);
        }
        // Restore the two cyclic corner entries with a rank-two
        // Woodbury correction to the tridiagonal solve.
        let n = rhs.len();
        let mut u_rhs = vec![0.0; n];
        let mut v_rhs = vec![0.0; n];
        u_rhs[0] = self.lower[0];
        v_rhs[n - 1] = self.upper[n - 1];
        let u = tridiagonal(&self.lower, &self.diag, &self.upper, &u_rhs)?;
        let v = tridiagonal(&self.lower, &self.diag, &self.upper, &v_rhs)?;
        let (a, b, c, d) = (1.0 + u[n - 1], v[n - 1], u[0], 1.0 + v[0]);
        let det = a * d - b * c;
        if !det.is_finite() || det.abs() < 1e-12 {
            return None;
        }
        let (r, s) = (solution[n - 1], solution[0]);
        let alpha = (d * r - b * s) / det;
        let beta = (a * s - c * r) / det;
        for i in 0..n {
            solution[i] -= alpha * u[i] + beta * v[i];
        }
        solution.iter().all(|x| x.is_finite()).then_some(solution)
    }
}

/// Thomas elimination for the noncyclic tridiagonal part. The intended
/// spline Jacobian is usually diagonally dominant; reject small pivots.
fn tridiagonal(lower: &[f64], diag: &[f64], upper: &[f64], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = rhs.len();
    let mut d = diag.to_vec();
    let mut x = rhs.to_vec();
    for i in 0..n {
        if !d[i].is_finite() || d[i].abs() < 1e-12 {
            return None;
        }
        if i + 1 < n {
            let multiplier = lower[i + 1] / d[i];
            d[i + 1] -= multiplier * upper[i];
            x[i + 1] -= multiplier * x[i];
        }
    }
    for i in (0..n).rev() {
        if i + 1 < n {
            x[i] -= upper[i] * x[i + 1];
        }
        x[i] /= d[i];
    }
    x.iter().all(|x| x.is_finite()).then_some(x)
}
