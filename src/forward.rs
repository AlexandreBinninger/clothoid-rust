//! Forward clothoid interpolation from a prescribed initial curvature.
//!
//! Adapted from the normalized angle formulation and empirical seed in
//! upstream Fresnel.cc, Copyright (c) 2020 Enrico Bertolazzi and Marco
//! Frego (BSD-2-Clause, see LICENSE-UPSTREAM). The curvature residual
//! compares against the requested curvature, rather than the mutated
//! curvature of the trial G1 fit.

use crate::{
    Clothoid, Error, Point, Pose,
    constructors::chord,
    fit::{CurvatureJet, g1_curvature_jet, relative_angle},
};
use std::f64::consts::PI;

impl Clothoid {
    /// Interpolate a final position from a prescribed initial pose and
    /// signed curvature. The final heading, length and curvature rate
    /// are determined by the normalized G1 family. General multi-turn
    /// solutions are not searched; infeasible data return NoConvergence.
    pub fn fit_forward(start: Pose, initial_curvature: f64, end: Point) -> Result<Self, Error> {
        if !start.is_finite() || !initial_curvature.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let (distance, direction) = chord(start.position, end)?;
        let phi0 = relative_angle(start.heading, direction);
        let target = initial_curvature * distance;
        if !target.is_finite() {
            return Err(Error::NumericalRange);
        }
        let seed = theta_seed(phi0, target);
        let problem = Forward { phi0, target };
        let jet = problem
            .newton(seed)
            .or_else(|| problem.bracketed(seed))
            .ok_or(Error::NoConvergence)?;
        let length = distance * jet.length;
        let dk = ((jet.kappa[1] - jet.kappa[0]) / distance) / length;
        if !length.is_finite() || length <= 0. || !dk.is_finite() {
            return Err(Error::NumericalRange);
        }
        let curve = Clothoid::new(start, initial_curvature, dk, length)?;
        let p = curve.end()?.pose.position;
        if ((p.x - end.x) / distance).hypot((p.y - end.y) / distance) > 1e-10 {
            return Err(Error::NoConvergence);
        }
        Ok(curve)
    }
}

struct Forward {
    phi0: f64,
    target: f64,
}

impl Forward {
    fn eval(&self, phi1: f64) -> Option<(f64, CurvatureJet)> {
        let j = g1_curvature_jet(self.phi0, phi1, 0.).ok()?;
        let f = j.kappa[0] - self.target;
        if f.is_finite() { Some((f, j)) } else { None }
    }
    fn tolerance(&self) -> f64 {
        2e-13 * (1. + self.target.abs())
    }
    fn newton(&self, mut angle: f64) -> Option<CurvatureJet> {
        let (mut f, mut j) = self.eval(angle)?;
        for _ in 0..24 {
            if f.abs() <= self.tolerance() {
                return Some(j);
            }
            let derivative = j.jac[0][1];
            if derivative.abs() < 1e-12 || !derivative.is_finite() {
                return None;
            }
            let mut step = (-f / derivative).clamp(-0.6, 0.6);
            let mut accepted = false;
            for _ in 0..16 {
                let trial = (angle + step).clamp(-PI, PI);
                if let Some((next, next_j)) = self.eval(trial)
                    && next.abs() < f.abs()
                {
                    angle = trial;
                    f = next;
                    j = next_j;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if !accepted {
                return None;
            }
        }
        if f.abs() <= self.tolerance() {
            Some(j)
        } else {
            None
        }
    }
    // Safeguarded fallback: the principal terminal-angle domain can
    // contain more than one root. Prefer the one nearest the seed.
    fn bracketed(&self, seed: f64) -> Option<CurvatureJet> {
        let mut brackets = Vec::new();
        let mut previous: Option<(f64, f64)> = None;
        let mut best: Option<(f64, CurvatureJet)> = None;
        for i in 0..=128 {
            let angle = (-PI) + (2. * PI) * (i as f64 / 128.);
            if let Some((f, j)) = self.eval(angle) {
                if f.abs() <= self.tolerance()
                    && best.as_ref().is_none_or(|(d, _)| (angle - seed).abs() < *d)
                {
                    best = Some(((angle - seed).abs(), j));
                }
                if let Some((a, fa)) = previous
                    && f.signum() != fa.signum()
                {
                    brackets.push((a, angle, fa));
                }
                previous = Some((angle, f));
            } else {
                previous = None;
            }
        }
        brackets.sort_by(|a, b| {
            (((a.0 + a.1) * 0.5 - seed).abs()).total_cmp(&((b.0 + b.1) * 0.5 - seed).abs())
        });
        for (mut lo, mut hi, mut flo) in brackets {
            for _ in 0..64 {
                let angle = lo + 0.5 * (hi - lo);
                let Some((f, j)) = self.eval(angle) else {
                    break;
                };
                if f.abs() <= self.tolerance() {
                    if best.as_ref().is_none_or(|(d, _)| (angle - seed).abs() < *d) {
                        best = Some(((angle - seed).abs(), j));
                    }
                    break;
                }
                if angle == lo || angle == hi {
                    break;
                }
                if f.signum() == flo.signum() {
                    lo = angle;
                    flo = f;
                } else {
                    hi = angle;
                }
            }
        }
        best.map(|(_, j)| j)
    }
}

// The upstream cubic approximation of dimensionless initial curvature
// in terms of the two chord-relative headings. Solve the equivalent
// depressed cubic in t=d*phi0+e*phi1 without external polynomial roots.
fn theta_seed(phi0: f64, k: f64) -> f64 {
    let x = phi0 * phi0;
    let a = -3.714 + x * 0.178;
    let b = -1.913 - x * 0.0753;
    let c = 0.999 + x * 0.03475;
    let d = 0.191 - x * 0.00703;
    let e = 0.500 + x * 0.00172;
    let kappa = |theta: f64| a * phi0 + b * theta + c * (d * phi0 + e * theta).powi(3);
    let lo = (-phi0 / 2. - 2.6).max(-PI);
    let hi = (-phi0 / 2. + 2.6).min(PI);
    let k_min = kappa(hi);
    let k_max = kappa(lo);
    let k = k.clamp(k_min.min(k_max), k_min.max(k_max));
    let p = b / (e * c);
    let q = (a * phi0 - b * d * phi0 / e - k) / c;
    let discriminant = (q / 2.).powi(2) + (p / 3.).powi(3);
    if discriminant > 0. {
        let t = (-q / 2. + discriminant.sqrt()).cbrt() + (-q / 2. - discriminant.sqrt()).cbrt();
        ((t - d * phi0) / e).clamp(-PI, PI)
    } else {
        let r = (-p / 3.).sqrt();
        let angle = (-q / (2. * r * r * r)).clamp(-1., 1.).acos() / 3.;
        (0..3)
            .map(|i| (2. * r * (angle - 2. * PI * i as f64 / 3.).cos() - d * phi0) / e)
            .min_by(|a, b| (a - phi0).abs().total_cmp(&(b - phi0).abs()))
            .unwrap_or(0.)
            .clamp(-PI, PI)
    }
}
