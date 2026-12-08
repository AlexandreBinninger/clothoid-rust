//! Additional G² Hermite constructions from the original Clothoids library:
//! G2solve2arc and G2solveCLC in ClothoidG2.cc, revision dafdc29a.
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.
//!
//! Reference: Bertolazzi and Frego, On the G² Hermite interpolation
//! problem with clothoids, <https://doi.org/10.1016/j.cam.2018.03.029>.

use crate::{
    Clothoid, CompositeCurve, Continuity, CurveSample, Error,
    fit::{ChordFrame, relative_angle},
    fresnel::{generalized, generalized_moments},
};

const POSITION_TOL: f64 = 5e-13;
const MAX_ITERATIONS: usize = 20;

#[derive(Clone, Copy)]
struct Problem {
    // Upstream uses the normalized chord from (-1,0) to (1,0).
    lambda: f64,
    theta0: f64,
    theta1: f64,
    k0: f64,
    k1: f64,
}

impl Problem {
    fn new(start: CurveSample, end: CurveSample) -> Result<(Self, ChordFrame), Error> {
        if !start.curvature.is_finite() || !end.curvature.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let frame = ChordFrame::new(start.pose, end.pose)?;
        let lambda = 0.5 * frame.chord;
        let k0 = start.curvature * lambda;
        let k1 = end.curvature * lambda;
        if lambda == 0. || !k0.is_finite() || !k1.is_finite() {
            return Err(Error::NumericalRange);
        }
        Ok((
            Self {
                lambda,
                theta0: frame.phi0,
                theta1: frame.phi1,
                k0,
                k1,
            },
            frame,
        ))
    }

    fn delta(self) -> f64 {
        self.theta1 - self.theta0
    }

    fn with_delta(self, delta: f64) -> Self {
        Self {
            theta1: self.theta0 + delta,
            ..self
        }
    }

    // Equation A from G2solve2arc::evalA and its derivatives.
    fn a(self, alpha: f64, length: f64) -> (f64, f64, f64) {
        let dk = self.k1 - self.k0;
        let sum = self.k0 + self.k1;
        let ak = alpha * dk;
        let twice_delta = 2. * self.delta();
        (
            alpha * (length * (ak - sum) + twice_delta),
            (2. * ak - sum) * length + twice_delta,
            alpha * (ak - sum),
        )
    }

    fn g(self, alpha: f64, l: f64, theta: f64, k: f64) -> Option<[f64; 2]> {
        let (a, _, _) = self.a(alpha, l);
        let m = generalized(a, alpha * k * l, theta).ok()?;
        Some([alpha * m.cos, alpha * m.sin])
    }

    fn g_jet(self, alpha: f64, l: f64, theta: f64, k: f64) -> Option<([f64; 2], [[f64; 2]; 2])> {
        let (a, a_alpha, a_l) = self.a(alpha, l);
        let m = generalized_moments(a, alpha * k * l, theta).ok()?;
        Some((
            [alpha * m[0].cos, alpha * m[0].sin],
            [
                [
                    m[0].cos - alpha * (0.5 * a_alpha * m[2].sin + l * k * m[1].sin),
                    -alpha * (0.5 * a_l * m[2].sin + alpha * k * m[1].sin),
                ],
                [
                    m[0].sin + alpha * (0.5 * a_alpha * m[2].cos + l * k * m[1].cos),
                    alpha * (0.5 * a_l * m[2].cos + alpha * k * m[1].cos),
                ],
            ],
        ))
    }

    fn two_residual(self, [alpha, l]: [f64; 2]) -> Option<[f64; 2]> {
        let a = self.g(alpha, l, self.theta0, self.k0)?;
        let b = self.g(alpha - 1., l, self.theta1, self.k1)?;
        Some([a[0] - b[0] - 2. / l, a[1] - b[1]])
    }

    fn two_jet(self, [alpha, l]: [f64; 2]) -> Option<([f64; 2], [[f64; 2]; 2])> {
        let (a, ja) = self.g_jet(alpha, l, self.theta0, self.k0)?;
        let (b, jb) = self.g_jet(alpha - 1., l, self.theta1, self.k1)?;
        Some((
            [a[0] - b[0] - 2. / l, a[1] - b[1]],
            [
                [ja[0][0] - jb[0][0], ja[0][1] - jb[0][1] + 2. / l / l],
                [ja[1][0] - jb[1][0], ja[1][1] - jb[1][1]],
            ],
        ))
    }

    fn solve_two(self) -> Option<[f64; 2]> {
        // Upstream's initial alpha=1/2 and total length=2.
        let mut x = [0.5, 2.];
        for _ in 0..MAX_ITERATIONS {
            let (f, j) = self.two_jet(x)?;
            if norm(f) * x[1] * 0.5 <= POSITION_TOL {
                return Some(x);
            }
            let d = solve_2x2(j, f)?;
            let nd = norm(d);
            let mut tau = 1.;
            let mut accepted = None;
            // Affine-invariant Newton line search from G2solve2arc.
            while tau >= 1e-6 {
                let y = [x[0] - tau * d[0], x[1] - tau * d[1]];
                if y[0] > 0.
                    && y[0] < 1.
                    && y[1] > 0.
                    && y[1].is_finite()
                    && let Some(fy) = self.two_residual(y)
                    && let Some(dy) = solve_2x2(j, fy)
                    && norm(dy) <= (1. - 0.5 * tau) * nd + 1e-6
                {
                    accepted = Some(y);
                    break;
                }
                tau *= 0.5;
            }
            x = accepted?;
        }
        let f = self.two_residual(x)?;
        (norm(f) * x[1] * 0.5 <= POSITION_TOL).then_some(x)
    }

    fn build_two(
        self,
        x: [f64; 2],
        start: CurveSample,
        end: CurveSample,
    ) -> Result<CompositeCurve, Error> {
        let [alpha, l] = x;
        let length = l * self.lambda;
        let l0 = alpha * length;
        let l1 = (1. - alpha) * length;
        // Eliminate the join curvature with the integrated heading law.
        let join = (2. * self.delta() / l - alpha * self.k0 - (1. - alpha) * self.k1) / self.lambda;
        let first = arc_to_curvature(start, join, l0)?;
        let last = arc_to_curvature(first.end()?, end.curvature, l1)?;
        validate([first, last], end, self.lambda)
    }

    // G2solveCLC's scalar equation, divided by k0*k1. This is the
    // perpendicular displacement constraint in the straight segment's frame.
    fn clc_jet(self, psi: f64) -> Option<(f64, f64)> {
        let d0 = psi - self.theta0;
        let d1 = psi - self.theta1;
        let a = d0 / self.k0;
        let b = d1 / self.k1;
        let m0 = generalized_moments(2. * d0, -2. * d0, d0).ok()?;
        let m1 = generalized_moments(2. * d1, -2. * d1, d1).ok()?;
        let (sin, cos) = psi.sin_cos();
        let f = a * m0[0].sin - b * m1[0].sin - sin;
        let df = m0[0].sin / self.k0 - m1[0].sin / self.k1
            + a * (m0[2].cos - 2. * m0[1].cos + m0[0].cos)
            - b * (m1[2].cos - 2. * m1[1].cos + m1[0].cos)
            - cos;
        (f.is_finite() && df.is_finite()).then_some((f, df))
    }

    fn clc_residual(self, psi: f64) -> Option<f64> {
        let d0 = psi - self.theta0;
        let d1 = psi - self.theta1;
        let m0 = generalized(2. * d0, -2. * d0, d0).ok()?;
        let m1 = generalized(2. * d1, -2. * d1, d1).ok()?;
        let f = d0 / self.k0 * m0.sin - d1 / self.k1 * m1.sin - psi.sin();
        f.is_finite().then_some(f)
    }

    fn solve_clc(self) -> Option<f64> {
        if self.k0 == 0. || self.k1 == 0. {
            return None;
        }
        let mut psi = 0.;
        for _ in 0..MAX_ITERATIONS {
            let (f, df) = self.clc_jet(psi)?;
            if f.abs() <= POSITION_TOL {
                return Some(psi);
            }
            let d = f / df;
            if !d.is_finite() || df == 0. {
                return None;
            }
            let mut tau = 1.;
            let mut accepted = None;
            while tau >= 1e-6 {
                let trial = psi - tau * d;
                if let Some(next) = self.clc_residual(trial)
                    && (next / df).abs() <= (1. - 0.5 * tau) * d.abs() + 1e-6
                {
                    accepted = Some(trial);
                    break;
                }
                tau *= 0.5;
            }
            psi = accepted?;
        }
        (self.clc_residual(psi)?.abs() <= POSITION_TOL).then_some(psi)
    }

    fn build_clc(
        self,
        psi: f64,
        start: CurveSample,
        end: CurveSample,
    ) -> Result<CompositeCurve, Error> {
        let d0 = psi - self.theta0;
        let d1 = psi - self.theta1;
        let m0 = generalized(2. * d0, -2. * d0, d0)?;
        let m1 = generalized(2. * d1, -2. * d1, d1)?;
        let a = d0 / self.k0;
        let b = d1 / self.k1;
        let l0 = 2. * a * self.lambda;
        let l1 = -2. * b * self.lambda;
        let lm = 2. * (psi.cos() + b * m1.cos - a * m0.cos) * self.lambda;
        if [l0, lm, l1].iter().any(|l| *l <= 0. || !l.is_finite()) {
            return Err(Error::NoConvergence);
        }
        let first = arc_to_curvature(start, 0., l0)?;
        // Keep the middle segment an exact straight line. The first
        // curvature evaluates to zero up to floating-point rounding.
        let middle = Clothoid::segment(first.end()?.pose, lm)?;
        let last = arc_to_curvature(middle.end()?, end.curvature, l1)?;
        validate([first, middle, last], end, self.lambda)
    }
}

fn norm([x, y]: [f64; 2]) -> f64 {
    x.hypot(y)
}

pub(crate) fn solve_2x2(j: [[f64; 2]; 2], f: [f64; 2]) -> Option<[f64; 2]> {
    let scale = j.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    if !scale.is_finite() || scale == 0. {
        return None;
    }
    let [[a, b], [c, d]] = j.map(|row| row.map(|x| x / scale));
    let [x, y] = f.map(|x| x / scale);
    let det = a.mul_add(d, -b * c);
    let step = [x.mul_add(d, -b * y) / det, a.mul_add(y, -x * c) / det];
    step.iter().all(|v| v.is_finite()).then_some(step)
}

fn arc_to_curvature(start: CurveSample, target: f64, length: f64) -> Result<Clothoid, Error> {
    if length <= 0. || !length.is_finite() {
        return Err(Error::NumericalRange);
    }
    let dk = (target - start.curvature) / length;
    if !dk.is_finite() {
        return Err(Error::NumericalRange);
    }
    Clothoid::new(start.pose, start.curvature, dk, length)
}

fn validate<const N: usize>(
    arcs: [Clothoid; N],
    end: CurveSample,
    lambda: f64,
) -> Result<CompositeCurve, Error> {
    let path = CompositeCurve::new(arcs, Continuity::G2)?;
    let actual = path.end()?;
    let error = ((actual.pose.position.x - end.pose.position.x) / lambda)
        .hypot((actual.pose.position.y - end.pose.position.y) / lambda)
        * 0.5;
    let k_error = (actual.curvature - end.curvature).abs() * lambda;
    if error > 1e-10
        || !error.is_finite()
        || relative_angle(actual.pose.heading, end.pose.heading).abs() > 1e-10
        || k_error > 1e-10 * (1. + (end.curvature * lambda).abs())
    {
        return Err(Error::NumericalRange);
    }
    Ok(path)
}

/// Fit two connected clothoids with matching endpoint positions,
/// tangent directions and curvatures, following upstream G2solve2arc.
///
/// This restricted family does not have a solution for all data.
/// Returns a two-segment G² composite or an error.
pub fn fit_g2_two_arc(start: CurveSample, end: CurveSample) -> Result<CompositeCurve, Error> {
    let (problem, frame) = Problem::new(start, end)?;
    let mut failure = Error::NoConvergence;
    for delta in [Some(problem.delta()), frame.adjacent_delta()]
        .into_iter()
        .flatten()
    {
        let p = problem.with_delta(delta);
        if let Some(root) = p.solve_two() {
            match p.build_two(root, start, end) {
                Ok(c) => return Ok(c),
                Err(e) => failure = e,
            }
        }
    }
    // In the rank-deficient single-clothoid case the join position is
    // arbitrary. Reconstruct from the G¹ length and prescribed curvatures.
    if let Ok(g1) = Clothoid::fit_g1(start.pose, end.pose) {
        let length = g1.length();
        let k_join = 0.5 * start.curvature + 0.5 * end.curvature;
        if let Ok(first) = arc_to_curvature(start, k_join, 0.5 * length)
            && let Ok(join) = first.end()
            && let Ok(second) = arc_to_curvature(join, end.curvature, 0.5 * length)
            && let Ok(path) = validate([first, second], end, problem.lambda)
        {
            return Ok(path);
        }
    }
    Err(failure)
}

/// Fit a clothoid, straight line, and clothoid with G² continuity,
/// following upstream G2solveCLC.
///
/// The endpoint curvatures must be nonzero and all three lengths
/// strictly positive. No solution exists for some endpoint data.
pub fn fit_g2_clc(start: CurveSample, end: CurveSample) -> Result<CompositeCurve, Error> {
    let (problem, frame) = Problem::new(start, end)?;
    let mut failure = Error::NoConvergence;
    for delta in [Some(problem.delta()), frame.adjacent_delta()]
        .into_iter()
        .flatten()
    {
        let p = problem.with_delta(delta);
        if let Some(psi) = p.solve_clc() {
            match p.build_clc(psi, start, end) {
                Ok(c) => return Ok(c),
                Err(e) => failure = e,
            }
        }
    }
    Err(failure)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jacobians_match_finite_differences() {
        let p = Problem {
            lambda: 0.5,
            theta0: -0.4,
            theta1: 0.6,
            k0: 0.3,
            k1: -0.2,
        };
        let x = [0.42, 2.3];
        let (_, j) = p.two_jet(x).unwrap();
        let h = 1e-5;
        for i in 0..2 {
            let mut plus = x;
            let mut minus = x;
            plus[i] += h;
            minus[i] -= h;
            let a = p.two_residual(plus).unwrap();
            let b = p.two_residual(minus).unwrap();
            for r in 0..2 {
                assert!(((a[r] - b[r]) / (2. * h) - j[r][i]).abs() < 1e-9);
            }
        }
        let psi = 0.1;
        let (_, df) = p.clc_jet(psi).unwrap();
        let fd = (p.clc_residual(psi + h).unwrap() - p.clc_residual(psi - h).unwrap()) / (2. * h);
        assert!((fd - df).abs() < 1e-9);
    }
}
