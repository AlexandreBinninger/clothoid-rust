//! Three-segment G² Hermite interpolation.
//!
//! The default solver follows upstream G2solve3arc (see g2_upstream.rs).
//! The original Rust fixed-ratio solver remains a bounded fallback for
//! configurations where the upstream initialization does not converge.

use crate::{
    Clothoid, CurveSample, Error,
    fit::{ChordFrame, relative_angle},
    fresnel,
};

/// A G²-continuous path composed of three clothoid segments.
///
/// Constructed by [Self::fit], which matches both endpoint positions,
/// tangent directions and signed curvatures. Curvature is continuous at
/// both joins, while its derivative may jump there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct G2Curve {
    segments: [Clothoid; 3],
    ends: [f64; 3],
}

impl G2Curve {
    /// Fit a G² Hermite path to two endpoint samples.
    ///
    /// Uses the upstream outer-length selection and midpoint solver, with
    /// the original fixed-ratio Rust solver as a fallback. Headings match
    /// modulo 2π. Convergence and global length optimality are not guaranteed.
    pub fn fit(start: CurveSample, end: CurveSample) -> Result<Self, Error> {
        fit_g2(start, end)
    }

    /// Fit with prescribed physical lengths for the first and last arcs.
    /// The middle arc length and the two join curvatures are solved.
    pub fn fit_fixed_lengths(
        start: CurveSample,
        end: CurveSample,
        first_length: f64,
        last_length: f64,
    ) -> Result<Self, Error> {
        crate::g2_upstream::fit_g2_fixed_lengths(start, end, first_length, last_length)
    }

    /// Fit using the upstream outer-length heuristic with its two
    /// approximate angular controls (radians). Nonpositive values select
    /// defaults. These are not hard bounds on the fitted path.
    pub fn fit_with_angle_limits(
        start: CurveSample,
        end: CurveSample,
        max_turn: f64,
        max_divergence: f64,
    ) -> Result<Self, Error> {
        crate::g2_upstream::fit_g2_with_angle_limits(start, end, max_turn, max_divergence)
    }

    /// The three clothoid segments, in traversal order.
    pub fn segments(&self) -> &[Clothoid; 3] {
        &self.segments
    }

    /// Cumulative arc length at the end of each segment.
    pub fn segment_ends(&self) -> [f64; 3] {
        self.ends
    }

    /// Total arc length.
    pub fn length(&self) -> f64 {
        self.ends[2]
    }

    /// Sample the path in its global arc-length domain.
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0.0 || s > self.length() {
            return Err(Error::ParameterOutOfRange);
        }
        let mut begin = 0.0;
        for (segment, end) in self.segments.iter().zip(self.ends) {
            if s <= end {
                // Use the stored segment length at joins, where subtraction
                // of cumulative lengths may be off by a rounding unit.
                let local = if s == end {
                    segment.length()
                } else {
                    (s - begin).min(segment.length())
                };
                return segment.sample(local);
            }
            begin = end;
        }
        Err(Error::ParameterOutOfRange)
    }

    pub fn start(&self) -> CurveSample {
        CurveSample {
            pose: self.segments[0].start(),
            curvature: self.segments[0].initial_curvature(),
        }
    }

    pub fn end(&self) -> Result<CurveSample, Error> {
        self.segments[2].end()
    }
    /// Convert to the reusable clothoid list for geometric operations.
    pub fn as_composite(&self) -> Result<crate::CompositeCurve, Error> {
        crate::CompositeCurve::from_g2(self)
    }

    pub fn bounding_box(&self) -> Result<crate::BoundingBox, Error> {
        let mut bbox = self.segments[0].bounding_box()?;
        for segment in &self.segments[1..] {
            bbox = bbox.union(&segment.bounding_box()?);
        }
        Ok(bbox)
    }

    pub fn project(&self, point: crate::Point) -> Result<crate::Projection, Error> {
        self.as_composite()?.project(point)
    }

    pub fn offset(&self, d: f64) -> Result<crate::CompositeOffsetCurve, Error> {
        self.as_composite()?.offset(d)
    }
}

/// Fit three connected clothoids with G² continuity.
///
/// Alias for [G2Curve::fit].
pub fn fit_g2(start: CurveSample, end: CurveSample) -> Result<G2Curve, Error> {
    match crate::g2_upstream::fit_g2_with_angle_limits(start, end, 0., 0.) {
        Ok(path) => Ok(path),
        // Retain the previous solver for difficult endpoint data, not
        // for invalid inputs. Fixed-length calls never use this fallback.
        Err(Error::NoConvergence | Error::NumericalRange) => fit_g2_fallback(start, end),
        Err(e) => Err(e),
    }
}

fn fit_g2_fallback(start: CurveSample, end: CurveSample) -> Result<G2Curve, Error> {
    if !start.curvature.is_finite() || !end.curvature.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    let frame = ChordFrame::new(start.pose, end.pose)?;
    let k0 = start.curvature * frame.chord;
    let k3 = end.curvature * frame.chord;
    if !k0.is_finite() || !k3.is_finite() {
        return Err(Error::NumericalRange);
    }

    let g1_length = Clothoid::fit_g1(start.pose, end.pose)
        .map(|curve| (curve.length() / frame.chord).clamp(1.0, 32.0))
        .unwrap_or(1.2);
    let mut best: Option<G2Curve> = None;
    let mut range_failure = false;
    let primary = frame.phi1 - frame.phi0;
    for delta in [Some(primary), frame.adjacent_delta()]
        .into_iter()
        .flatten()
    {
        // Different outer length fractions provide additional feasible
        // curvature profiles without increasing the dimension of the solve.
        'ratios: for f in [1.0 / 3.0, 0.25, 0.4, 0.15, 0.45] {
            let problem = Problem {
                phi0: frame.phi0,
                delta,
                k0,
                k3,
                f,
            };
            for length in [g1_length, 1.0, 1.5, 2.5, 4.0, 8.0] {
                let w = problem.initial_contrast(length);
                for seed in [w, 0.0, w + 3.0, w - 3.0] {
                    if let Some((length, contrast)) = problem.solve(length, seed) {
                        match problem.build(length, contrast, frame.chord, start, end) {
                            Ok(curve) => {
                                if best.is_none_or(|current| curve.length() < current.length()) {
                                    best = Some(curve);
                                }
                                // Prefer the first converged ratio and seed
                                // rather than exhaustively optimizing.
                                break 'ratios;
                            }
                            Err(_) => range_failure = true,
                        }
                    }
                }
            }
        }
    }
    best.ok_or(if range_failure {
        Error::NumericalRange
    } else {
        Error::NoConvergence
    })
}

#[derive(Clone, Copy)]
struct Problem {
    phi0: f64,
    delta: f64,
    // Endpoint curvatures multiplied by chord length.
    k0: f64,
    k3: f64,
    // First and last arc length fraction; middle fraction is 1-2*f.
    f: f64,
}

struct Evaluation {
    residual: [f64; 2],
    // Column 0: derivative w.r.t. log-length, column 1: contrast.
    jac: [[f64; 2]; 2],
}

impl Evaluation {
    fn norm(&self) -> f64 {
        self.residual[0].hypot(self.residual[1])
    }
}

const LOG_MAX_LENGTH: f64 = 4.158_883_083_359_671_5; // ln(64)
const MAX_CONTRAST: f64 = 128.0;
const POSITION_TOL: f64 = 5e-13;

impl Problem {
    fn fractions(self) -> [f64; 3] {
        [self.f, 1.0 - 2.0 * self.f, self.f]
    }

    // Integrated curvatures p_i = curvature_i * total_length.
    // The trapezoidal integral of curvature is the heading change:
    // 2*delta = f*(p0+p3) + (1-f)*(p1+p2).
    // Choose p1=sum/2+w, p2=sum/2-w.
    fn profile(self, length: f64, w: f64) -> ([f64; 4], [[f64; 4]; 2]) {
        let p0 = self.k0 * length;
        let p3 = self.k3 * length;
        let half_sum = (self.delta - 0.5 * self.f * (p0 + p3)) / (1.0 - self.f);
        let half_sum_log = -0.5 * self.f * (p0 + p3) / (1.0 - self.f);
        (
            [p0, half_sum + w, half_sum - w, p3],
            [[p0, half_sum_log, half_sum_log, p3], [0.0, 1.0, -1.0, 0.0]],
        )
    }

    fn initial_contrast(self, length: f64) -> f64 {
        // Linearize sin(theta) about zero: choose the curvature contrast
        // that makes the mean heading zero.
        let (p, dp) = self.profile(length, 0.0);
        let mut theta = self.phi0;
        let mut theta_w = 0.0;
        let mut mean = 0.0;
        let mut mean_w = 0.0;
        for (i, f) in self.fractions().into_iter().enumerate() {
            mean += f * (theta + f * (2.0 * p[i] + p[i + 1]) / 6.0);
            mean_w += f * (theta_w + f * (2.0 * dp[1][i] + dp[1][i + 1]) / 6.0);
            theta += 0.5 * f * (p[i] + p[i + 1]);
            theta_w += 0.5 * f * (dp[1][i] + dp[1][i + 1]);
        }
        (-mean / mean_w).clamp(-MAX_CONTRAST, MAX_CONTRAST)
    }

    fn evaluate(self, log_length: f64, w: f64) -> Option<Evaluation> {
        let length = log_length.exp();
        let (p, dp) = self.profile(length, w);
        let mut theta = self.phi0;
        let mut theta_d = [0.0; 2];
        let mut xy = [0.0; 2];
        let mut jac = [[0.0; 2]; 2];
        for (i, f) in self.fractions().into_iter().enumerate() {
            let b = f * p[i];
            let q = 0.5 * f * (p[i + 1] - p[i]);
            let m = fresnel::integrate::<3>(q, b, theta).ok()?;
            xy[0] += f * m[0].cos;
            xy[1] += f * m[0].sin;
            for z in 0..2 {
                let db = f * dp[z][i];
                let dq = 0.5 * f * (dp[z][i + 1] - dp[z][i]);
                jac[0][z] -= f * (theta_d[z] * m[0].sin + db * m[1].sin + dq * m[2].sin);
                jac[1][z] += f * (theta_d[z] * m[0].cos + db * m[1].cos + dq * m[2].cos);
                theta_d[z] += 0.5 * f * (dp[z][i] + dp[z][i + 1]);
            }
            theta += 0.5 * f * (p[i] + p[i + 1]);
        }
        for i in 0..2 {
            jac[i][0] = length * (jac[i][0] + xy[i]);
            jac[i][1] *= length;
        }
        let residual = [length * xy[0] - 1.0, length * xy[1]];
        if residual
            .iter()
            .chain(jac.iter().flatten())
            .all(|x| x.is_finite())
        {
            Some(Evaluation { residual, jac })
        } else {
            None
        }
    }

    fn solve(self, length: f64, w: f64) -> Option<(f64, f64)> {
        let mut log_l = length.ln().clamp(0.0, LOG_MAX_LENGTH);
        let mut w = w.clamp(-MAX_CONTRAST, MAX_CONTRAST);
        let mut value = self.evaluate(log_l, w)?;
        for _ in 0..64 {
            if value.norm() <= POSITION_TOL {
                return Some((log_l.exp(), w));
            }
            let [[a, b], [c, d]] = value.jac;
            let [x, y] = value.residual;
            let det = a * d - b * c;
            // Newton and a scaled steepest-descent fallback for nearly
            // singular Jacobians or when Newton does not reduce residual.
            let gradient = [a * x + c * y, b * x + d * y];
            let grad_scale = (a * a + b * b + c * c + d * d).max(1e-30);
            let directions = [
                [(b * y - d * x) / det, (c * x - a * y) / det],
                [-gradient[0] / grad_scale, -gradient[1] / grad_scale],
            ];
            let mut accepted = None;
            for [dl, dw] in directions {
                if !dl.is_finite() || !dw.is_finite() {
                    continue;
                }
                let scale = dl.abs().max(dw.abs() / 8.0).max(1.0);
                let mut step = 1.0 / scale;
                for _ in 0..18 {
                    let next_l = (log_l + step * dl).clamp(0.0, LOG_MAX_LENGTH);
                    let next_w = (w + step * dw).clamp(-MAX_CONTRAST, MAX_CONTRAST);
                    if let Some(next) = self.evaluate(next_l, next_w)
                        && next.norm() < value.norm()
                    {
                        accepted = Some((next_l, next_w, next));
                        break;
                    }
                    step *= 0.5;
                }
                if accepted.is_some() {
                    break;
                }
            }
            let (next_l, next_w, next) = accepted?;
            log_l = next_l;
            w = next_w;
            value = next;
        }
        None
    }

    fn build(
        self,
        length: f64,
        w: f64,
        chord: f64,
        start: CurveSample,
        end: CurveSample,
    ) -> Result<G2Curve, Error> {
        let (p, _) = self.profile(length, w);
        let dimensional_length = length * chord;
        if !dimensional_length.is_finite() || dimensional_length <= 0.0 {
            return Err(Error::NumericalRange);
        }
        let targets = [
            p[1] / dimensional_length,
            p[2] / dimensional_length,
            end.curvature,
        ];
        let lengths = self.fractions().map(|f| dimensional_length * f);
        build_profile(start, end, chord, lengths, [targets[0], targets[1]])
    }
}

/// Construct a validated three-arc path sequentially, sharing the exact
/// stored position, heading and curvature at each join.
pub(crate) fn build_profile(
    start: CurveSample,
    end: CurveSample,
    chord: f64,
    lengths: [f64; 3],
    joins: [f64; 2],
) -> Result<G2Curve, Error> {
    let targets = [joins[0], joins[1], end.curvature];
    let mut segments = [Clothoid::segment(start.pose, 0.0)?; 3];
    let mut ends = [0.0; 3];
    let mut current = start;
    let mut s = 0.0;
    for (i, segment_length) in lengths.into_iter().enumerate() {
        if segment_length <= 0.0 || !segment_length.is_finite() {
            return Err(Error::NumericalRange);
        }
        let rate = (targets[i] - current.curvature) / segment_length;
        if !rate.is_finite() {
            return Err(Error::NumericalRange);
        }
        let segment = Clothoid::new(current.pose, current.curvature, rate, segment_length)?;
        current = segment.end()?;
        let next = s + segment_length;
        if !next.is_finite() || next <= s {
            return Err(Error::NumericalRange);
        }
        s = next;
        segments[i] = segment;
        ends[i] = s;
    }
    let error = ((current.pose.position.x - end.pose.position.x) / chord)
        .hypot((current.pose.position.y - end.pose.position.y) / chord);
    let curvature_error = (current.curvature - end.curvature).abs() * chord;
    if !error.is_finite()
        || error > 1e-10
        || relative_angle(current.pose.heading, end.pose.heading).abs() > 1e-10
        || !curvature_error.is_finite()
        || curvature_error > 1e-10 * (1.0 + (end.curvature * chord).abs())
    {
        return Err(Error::NumericalRange);
    }
    Ok(G2Curve { segments, ends })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn analytic_jacobian_matches_finite_differences() {
        let problem = Problem {
            phi0: -0.4,
            delta: 0.9,
            k0: 0.3,
            k3: -0.2,
            f: 0.3,
        };
        let log_l = 0.3;
        let w = 1.7;
        let e = problem.evaluate(log_l, w).unwrap();
        let h = 1e-5;
        for (j, (dl, dw)) in [(h, 0.0), (0.0, h)].into_iter().enumerate() {
            let plus = problem.evaluate(log_l + dl, w + dw).unwrap();
            let minus = problem.evaluate(log_l - dl, w - dw).unwrap();
            for (i, row) in e.jac.iter().enumerate() {
                let fd = (plus.residual[i] - minus.residual[i]) / (2.0 * h);
                assert!((fd - row[j]).abs() < 1e-9);
            }
        }
    }
}
