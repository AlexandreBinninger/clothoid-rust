//! Variational objectives P4–P9 from upstream ClothoidListG2.cc
//! (pinned revision dafdc29a) and the 2018 spline interpolation paper.
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.
//!
//! Upstream uses a general constrained NLP solver. Here the existing
//! clamped G² spline solve eliminates the interior headings, leaving
//! a two-dimensional reduced objective in the endpoint headings.

use super::{ClothoidSpline, Problem, SplineBoundary};
use crate::{
    Error, Point,
    fit::{g1_curvature_jet, relative_angle},
};
use std::f64::consts::PI;

/// The original Clothoids variational spline objectives (P4–P9).
///
/// All require one clothoid per waypoint interval and continuous
/// curvature at the interior knots. The two endpoint headings are free.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplineObjective {
    /// P4: squared curvature rates of the first and last segments.
    EndpointCurvatureRate,
    /// P5: sum of first and last segment lengths.
    EndpointLength,
    /// P6: total spline length.
    Length,
    /// P7: integral of squared signed curvature.
    BendingEnergy,
    /// P8: integral of squared curvature rate.
    CurvatureRateEnergy,
    /// P9: integral of squared unit-speed jerk, curvature^4 + curvature_rate^2.
    JerkEnergy,
}

impl SplineObjective {
    fn weight(self, index: usize, count: usize) -> f64 {
        match self {
            Self::EndpointCurvatureRate | Self::EndpointLength => {
                f64::from(index == 0) + f64::from(index + 1 == count)
            }
            _ => 1.,
        }
    }

    /// Value and partial derivatives with respect to length, initial
    /// curvature and final curvature of one clothoid. The midpoint
    /// curvature and half-change give stable nonnegative integrals.
    fn segment(self, l: f64, k0: f64, k1: f64) -> (f64, [f64; 3]) {
        let m = 0.5 * k0 + 0.5 * k1;
        let d = 0.5 * k1 - 0.5 * k0;
        let dk = (k1 - k0) / l;
        match self {
            Self::EndpointCurvatureRate => {
                let f = dk * dk;
                (f, [-2. * f / l, -2. * dk / l, 2. * dk / l])
            }
            Self::EndpointLength | Self::Length => (l, [1., 0., 0.]),
            Self::BendingEnergy => {
                let f = m * m + d * d / 3.;
                (l * f, [f, l * (m - d / 3.), l * (m + d / 3.)])
            }
            Self::CurvatureRateEnergy => (l * dk * dk, [-dk * dk, -2. * dk, 2. * dk]),
            Self::JerkEnergy => {
                let (m2, d2) = (m * m, d * d);
                let f = m2 * m2 + 2. * m2 * d2 + d2 * d2 / 5.;
                let fm = 4. * m * (m2 + d2);
                let fd = 4. * d * (m2 + d2 / 5.);
                (
                    l * (f + dk * dk),
                    [
                        f - dk * dk,
                        0.5 * l * (fm - fd) - 2. * dk,
                        0.5 * l * (fm + fd) + 2. * dk,
                    ],
                )
            }
        }
    }
}

impl ClothoidSpline {
    /// Interpolate waypoints while locally minimizing an upstream P4–P9
    /// objective. Endpoint tangent directions are free; all interior
    /// joins satisfy G² continuity.
    ///
    /// Uses one clothoid per interval and the upstream heading bounds.
    /// If the constrained reduced solve fails, returns an error rather
    /// than silently switching to a different interpolation family.
    pub fn interpolate_optimized(
        points: &[Point],
        objective: SplineObjective,
    ) -> Result<Self, Error> {
        optimize(points, objective)
    }

    /// Compute a P4–P9 objective in physical units on the stored segments.
    pub fn objective_value(&self, objective: SplineObjective) -> Result<f64, Error> {
        let arcs = self.segments();
        let mut value = 0.;
        for (i, c) in arcs.iter().enumerate() {
            let w = objective.weight(i, arcs.len());
            if w == 0. {
                continue;
            }
            let (f, _) = objective.segment(
                c.length(),
                c.initial_curvature(),
                c.curvature_at(c.length())?,
            );
            value += w * f;
        }
        if value.is_finite() {
            Ok(value)
        } else {
            Err(Error::NumericalRange)
        }
    }
}

struct Reduced<'a> {
    problem: Problem<'a>,
    objective: SplineObjective,
    scale: f64,
    lower: Vec<f64>,
    upper: Vec<f64>,
}

struct Evaluation {
    theta: Vec<f64>,
    value: f64,
    gradient: [f64; 2],
}

impl Reduced<'_> {
    fn evaluate(&self, mut theta: Vec<f64>, ends: [f64; 2]) -> Result<Evaluation, Error> {
        let n = theta.len();
        theta[0] = ends[0];
        theta[n - 1] = ends[1];
        theta = self.problem.solve_with_tolerance(theta, 1e-13)?;
        if theta
            .iter()
            .zip(&self.lower)
            .zip(&self.upper)
            .any(|((&t, &lo), &hi)| t < lo || t > hi)
        {
            return Err(Error::NoConvergence);
        }
        let mut gradient = vec![0.; n];
        let mut value = 0.;
        for (i, c) in self.problem.chords.iter().enumerate() {
            let w = self.objective.weight(i, n - 1);
            if w == 0. {
                continue;
            }
            let jet = g1_curvature_jet(theta[i], theta[i + 1], c.direction)?;
            // Normalize all lengths by the same scale. This multiplies
            // each objective by a constant and preserves its minimizer.
            let d = c.length / self.scale;
            let l = jet.length * d;
            let k0 = jet.kappa[0] / d;
            let k1 = jet.kappa[1] / d;
            let (f, p) = self.objective.segment(l, k0, k1);
            value += w * f;
            for j in 0..2 {
                gradient[i + j] += w
                    * (p[0] * jet.length_jac[j] * d
                        + (p[1] * jet.jac[0][j] + p[2] * jet.jac[1][j]) / d);
            }
        }
        let mut reduced = [gradient[0], gradient[n - 1]];
        if n > 2 {
            // At fixed endpoint headings the interior constraint Jacobian
            // is tridiagonal. For each endpoint e, J_I * dtheta_I/de=-J_e.
            let sys = self.problem.system(&theta)?;
            let mut rhs = vec![0.; n - 2];
            rhs[0] = -sys.lower[0];
            let left = sys.solve(&rhs, false).ok_or(Error::NoConvergence)?;
            rhs.fill(0.);
            rhs[n - 3] = -sys.upper[n - 3];
            let right = sys.solve(&rhs, false).ok_or(Error::NoConvergence)?;
            for (i, g) in gradient[1..n - 1].iter().enumerate() {
                reduced[0] += g * left[i];
                reduced[1] += g * right[i];
            }
        }
        if !value.is_finite() || reduced.iter().any(|x| !x.is_finite()) {
            return Err(Error::NumericalRange);
        }
        Ok(Evaluation {
            theta,
            value,
            gradient: reduced,
        })
    }
}

// Upstream xy_to_guess_angle: accumulated chord directions, inverse-
// length weighted headings and bounds enlarged by 0.99*pi.
fn heading_guess(problem: &Problem<'_>) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = problem.points.len();
    let mut omega = vec![problem.chords[0].direction];
    for c in &problem.chords[1..] {
        let previous = *omega.last().unwrap();
        omega.push(previous + relative_angle(c.direction, previous));
    }
    let mut theta = vec![0.; n];
    let mut lower = vec![0.; n];
    let mut upper = vec![0.; n];
    for i in 0..n {
        let a = omega[i.saturating_sub(1)];
        let b = omega[i.min(n - 2)];
        theta[i] = if i == 0 || i == n - 1 {
            a
        } else {
            let left = problem.chords[i - 1].length;
            let right = problem.chords[i].length;
            let scale = left.max(right);
            a + (b - a) * (left / scale) / (left / scale + right / scale)
        };
        lower[i] = a.min(b) - 0.99 * PI;
        upper[i] = a.max(b) + 0.99 * PI;
    }
    (theta, lower, upper)
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn norm(a: [f64; 2]) -> f64 {
    a[0].hypot(a[1])
}
fn ends(theta: &[f64]) -> [f64; 2] {
    [theta[0], theta[theta.len() - 1]]
}

fn projected_gradient(g: [f64; 2], x: [f64; 2], lo: [f64; 2], hi: [f64; 2]) -> [f64; 2] {
    std::array::from_fn(|i| {
        if (x[i] <= lo[i] && g[i] > 0.) || (x[i] >= hi[i] && g[i] < 0.) {
            0.
        } else {
            g[i]
        }
    })
}

fn identity(scale: f64) -> [[f64; 2]; 2] {
    [[scale, 0.], [0., scale]]
}

/// Inverse BFGS update for the two free endpoint headings.
fn update_inverse(h: [[f64; 2]; 2], s: [f64; 2], y: [f64; 2]) -> Option<[[f64; 2]; 2]> {
    let sy = dot(s, y);
    if sy <= 1e-12 * norm(s) * norm(y) || !sy.is_finite() || sy <= 0. {
        return None;
    }
    let hy = [dot(h[0], y), dot(h[1], y)];
    let factor = (sy + dot(y, hy)) / sy / sy;
    let next = std::array::from_fn(|i| {
        std::array::from_fn(|j| h[i][j] + factor * s[i] * s[j] - (hy[i] * s[j] + s[i] * hy[j]) / sy)
    });
    next.iter().flatten().all(|x| x.is_finite()).then_some(next)
}

fn optimize(points: &[Point], objective: SplineObjective) -> Result<ClothoidSpline, Error> {
    // Use the clamped system's interior unknowns; endpoint values
    // are supplied explicitly for each reduced evaluation.
    let problem = Problem::new(
        points,
        SplineBoundary::Clamped {
            start_heading: 0.,
            end_heading: 0.,
        },
    )?;
    let (guess, lower, upper) = heading_guess(&problem);
    let scale = problem
        .chords
        .iter()
        .map(|c| c.length)
        .fold(0.0_f64, f64::max);
    let reduced = Reduced {
        problem,
        objective,
        scale,
        lower,
        upper,
    };
    let lo = ends(&reduced.lower);
    let hi = ends(&reduced.upper);
    let mut current = reduced.evaluate(guess.clone(), ends(&guess))?;
    let mut h = identity(1. / norm(current.gradient).max(1.));
    for _ in 0..100 {
        let x = ends(&current.theta);
        let g = projected_gradient(current.gradient, x, lo, hi);
        let tolerance = 1e-10 * (1. + current.value.abs() / points.len() as f64);
        if norm(g) <= tolerance {
            return reduced.problem.build(&current.theta);
        }
        // A conservative line search keeps endpoint angles within their
        // upstream bounds and re-solves the interior constraints.
        let mut accepted = None;
        for mut p in [[-dot(h[0], g), -dot(h[1], g)], [-g[0], -g[1]]] {
            let scale = norm(p).max(1.);
            p = p.map(|v| v / scale);
            let mut tau = 1.;
            for _ in 0..25 {
                let next = std::array::from_fn(|i| (x[i] + tau * p[i]).clamp(lo[i], hi[i]));
                let step = [next[0] - x[0], next[1] - x[1]];
                let descent = dot(current.gradient, step);
                if descent < 0.
                    && let Ok(candidate) = reduced.evaluate(current.theta.clone(), next)
                {
                    let armijo = candidate.value
                        <= current.value + 1e-4 * descent + 8. * f64::EPSILON * current.value.abs();
                    // Very near stationarity, the tiny objective change
                    // can be below the error from the inner continuity
                    // solve. Allow a gradient-decreasing polishing step
                    // only within that numerical objective allowance.
                    let polish = norm(step) <= 1e-5
                        && (candidate.value - current.value).abs()
                            <= 1e-11 * (1. + current.value.abs())
                        && norm(projected_gradient(candidate.gradient, next, lo, hi)) < norm(g);
                    if armijo || polish {
                        accepted = Some((candidate, step));
                        break;
                    }
                }
                tau *= 0.5;
            }
            if accepted.is_some() {
                break;
            }
        }
        let (next, step) = accepted.ok_or(Error::NoConvergence)?;
        let y = [
            next.gradient[0] - current.gradient[0],
            next.gradient[1] - current.gradient[1],
        ];
        h = update_inverse(h, step, y)
            .unwrap_or_else(|| identity(1. / norm(next.gradient).max(1.)));
        current = next;
    }
    Err(Error::NoConvergence)
}

#[cfg(test)]
mod tests {
    use super::*;

    const OBJECTIVES: [SplineObjective; 6] = [
        SplineObjective::EndpointCurvatureRate,
        SplineObjective::EndpointLength,
        SplineObjective::Length,
        SplineObjective::BendingEnergy,
        SplineObjective::CurvatureRateEnergy,
        SplineObjective::JerkEnergy,
    ];

    #[test]
    fn segment_derivatives_match_finite_differences() {
        let x = [1.3, -0.4, 0.7];
        for objective in OBJECTIVES {
            let (_, g) = objective.segment(x[0], x[1], x[2]);
            for i in 0..3 {
                let mut a = x;
                let mut b = x;
                a[i] += 1e-5;
                b[i] -= 1e-5;
                let fd = (objective.segment(a[0], a[1], a[2]).0
                    - objective.segment(b[0], b[1], b[2]).0)
                    / 2e-5;
                assert!((fd - g[i]).abs() < 1e-9, "{objective:?}");
            }
        }
    }

    #[test]
    fn reduced_gradient_matches_finite_differences() {
        let points = [
            Point::new(0., 0.),
            Point::new(1., 0.5),
            Point::new(2.5, 1.2),
            Point::new(4., 0.3),
            Point::new(5., 0.6),
        ];
        for objective in OBJECTIVES {
            let problem = Problem::new(
                &points,
                SplineBoundary::Clamped {
                    start_heading: 0.,
                    end_heading: 0.,
                },
            )
            .unwrap();
            let (guess, lower, upper) = heading_guess(&problem);
            let scale = problem
                .chords
                .iter()
                .map(|c| c.length)
                .fold(0.0_f64, f64::max);
            let reduced = Reduced {
                problem,
                objective,
                scale,
                lower,
                upper,
            };
            let x = ends(&guess);
            let e = reduced.evaluate(guess, x).unwrap();
            for i in 0..2 {
                let mut a = x;
                let mut b = x;
                a[i] += 1e-5;
                b[i] -= 1e-5;
                let fd = (reduced.evaluate(e.theta.clone(), a).unwrap().value
                    - reduced.evaluate(e.theta.clone(), b).unwrap().value)
                    / 2e-5;
                assert!(
                    (fd - e.gradient[i]).abs() < 1e-7 * (1. + fd.abs()),
                    "{objective:?}: {fd} != {}",
                    e.gradient[i]
                );
            }
        }
    }
}
