//! Open and periodic biarc spline objectives from Bertolazzi, Frego and Biral (2021).
//! See <https://doi.org/10.14733/cadaps.2021.66-85>, sections 3–4.
//! The derivatives and banded Newton solver are an independent Rust
//! implementation of the published mathematical formulation.

use super::{BiarcSpline, balanced, relative_angle};
use crate::{Error, Point, Pose};
use std::f64::consts::{PI, TAU};

/// Variational objective for a G¹ spline of balanced biarcs.
///
/// P1–P3 refer to the authors' 2021 biarc paper, not the P1–P9
/// objectives for G² clothoid splines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BiarcObjective {
    /// P1: total arc length.
    Length,
    /// P2: integral of absolute curvature (total turning).
    AbsoluteCurvature,
    /// P3: integral of squared curvature (bending energy).
    BendingEnergy,
}

impl BiarcSpline {
    /// Fit an open spline through the points, optimizing all waypoint
    /// headings, including both endpoints. Consecutive chords must not
    /// reverse direction exactly. Uses the paper's chord-relative angular
    /// bounds and weighted initial guess, with a small numerical inset at
    /// singular backward headings. P2 uses smooth absolute-value
    /// continuation. The nonlinear solver seeks a local minimum.
    pub fn interpolate_optimized(
        points: &[Point],
        objective: BiarcObjective,
    ) -> Result<Self, Error> {
        Self::fit_optimized(points, objective, false)
    }

    /// Fit a closed G¹ biarc spline with a shared tangent at its seam.
    /// At least three distinct consecutive points are required. The
    /// first point may optionally be repeated at the end. The winding
    /// of the tangent directions follows the unwrapped polygon chords.
    /// Curvature is not constrained to be continuous at the seam.
    pub fn interpolate_periodic(
        points: &[Point],
        objective: BiarcObjective,
    ) -> Result<Self, Error> {
        Self::fit_optimized(points, objective, true)
    }

    fn fit_optimized(
        points: &[Point],
        objective: BiarcObjective,
        periodic: bool,
    ) -> Result<Self, Error> {
        let closed;
        let points = if periodic {
            let unique = if points.len() > 1 && points.first() == points.last() {
                &points[..points.len() - 1]
            } else {
                points
            };
            if unique.len() < 3 {
                return Err(Error::InsufficientPoints);
            }
            closed = unique
                .iter()
                .copied()
                .chain(std::iter::once(unique[0]))
                .collect::<Vec<_>>();
            closed.as_slice()
        } else {
            points
        };
        let (chords, mut bounds, mut theta) = setup(points)?;
        let winding = if periodic {
            // Lift the first chord to the branch immediately following
            // the last chord, then identify the terminal heading with
            // the initial heading plus that integer number of turns.
            let (dl, wl) = chords[chords.len() - 1];
            let (dr, wr) = chords[0];
            let delta = relative_angle(wr, wl);
            if PI - delta.abs() <= 1e-12 {
                return Err(Error::NoConvergence);
            }
            let turn = ((wl + delta - wr) / TAU).round() * TAU;
            let (bound, guess) = knot_guess(dl, wl - turn, dr, wr);
            bounds.pop();
            theta.pop();
            bounds[0] = bound;
            theta[0] = guess;
            Some(turn)
        } else {
            None
        };
        let scale = match objective {
            BiarcObjective::Length => chords.iter().map(|c| c.0).fold(0., f64::max),
            BiarcObjective::BendingEnergy => {
                chords.iter().map(|c| c.0).fold(f64::INFINITY, f64::min)
            }
            BiarcObjective::AbsoluteCurvature => 1.,
        };
        let stages: &[f64] = if objective == BiarcObjective::AbsoluteCurvature {
            &[1e-2, 1e-4, 1e-6]
        } else {
            &[0.]
        };
        for &epsilon in stages {
            optimize(
                &mut theta, &chords, &bounds, objective, scale, epsilon, winding,
            )?;
        }
        // Preserve the exact chord-relative angle branch used by
        // the optimization, rather than reselecting a biarc branch.
        let mut segments = Vec::with_capacity(2 * chords.len());
        for (i, &(d, w)) in chords.iter().enumerate() {
            let start = Pose {
                position: points[i],
                heading: theta[i],
            };
            let end = Pose {
                position: points[i + 1],
                heading: if i + 1 == theta.len() {
                    theta[0] + winding.unwrap_or(0.)
                } else {
                    theta[i + 1]
                },
            };
            segments.extend_from_slice(
                balanced(start, end, d, start.heading - w, end.heading - w)?.arcs(),
            );
        }
        Self::from_segments(segments)
    }

    /// Evaluate the physical objective of the resulting circular arcs.
    /// The absolute curvature integral is evaluated without smoothing.
    pub fn objective_value(&self, objective: BiarcObjective) -> f64 {
        self.as_composite()
            .segments()
            .iter()
            .map(|arc| {
                let k = arc.initial_curvature();
                let l = arc.length();
                match objective {
                    BiarcObjective::Length => l,
                    BiarcObjective::AbsoluteCurvature => k.abs() * l,
                    BiarcObjective::BendingEnergy => (k * l) * k,
                }
            })
            .sum()
    }
}

type Chord = (f64, f64);
type Bounds = (f64, f64);
type Setup = (Vec<Chord>, Vec<Bounds>, Vec<f64>);

fn setup(points: &[Point]) -> Result<Setup, Error> {
    if points.len() < 2 {
        return Err(Error::InsufficientPoints);
    }
    if points.iter().any(|p| !p.is_finite()) {
        return Err(Error::NonFiniteInput);
    }
    let mut chords: Vec<Chord> = Vec::with_capacity(points.len() - 1);
    for p in points.windows(2) {
        let dx = p[1].x - p[0].x;
        let dy = p[1].y - p[0].y;
        let d = dx.hypot(dy);
        if d == 0. {
            return Err(Error::CoincidentEndpoints);
        }
        if !d.is_finite() {
            return Err(Error::NumericalRange);
        }
        let angle = dy.atan2(dx);
        let omega = if let Some(&(_, prev)) = chords.last() {
            let delta = relative_angle(angle, prev);
            if PI - delta.abs() <= 1e-12 {
                return Err(Error::NoConvergence);
            }
            prev + delta
        } else {
            angle
        };
        chords.push((d, omega));
    }
    let mut theta = Vec::with_capacity(points.len());
    let mut bounds = Vec::with_capacity(points.len());
    for i in 0..points.len() {
        let (dl, wl) = chords[i.saturating_sub(1)];
        let (dr, wr) = chords[i.min(chords.len() - 1)];
        let (bound, guess) = knot_guess(dl, wl, dr, wr);
        theta.push(guess);
        bounds.push(bound);
    }
    Ok((chords, bounds, theta))
}

fn knot_guess(dl: f64, wl: f64, dr: f64, wr: f64) -> (Bounds, f64) {
    let margin = PI - 1e-6;
    let scale = dl.max(dr);
    let bound = (wl.max(wr) - margin, wl.min(wr) + margin);
    let guess = wl + (wr - wl) * (dl / scale) / (dl / scale + dr / scale);
    (bound, guess.clamp(bound.0, bound.1))
}

// Value and first two derivatives of a univariate function.
type Derivatives = [f64; 3];

fn inverse_sinc(x: f64) -> Derivatives {
    if x.abs() < 0.02 {
        let z = x * x;
        [
            1. + z * (1. / 6. + z * (7. / 360. + z * 31. / 15120.)),
            x * (1. / 3. + z * (7. / 90. + z * 31. / 2520.)),
            1. / 3. + z * (7. / 30. + z * 31. / 504.),
        ]
    } else {
        let (s, c) = x.sin_cos();
        let v = x / s;
        let cot = c / s;
        let d = 1. / s - v * cot;
        [v, d, v * (1. + 2. * cot * cot) - 2. * cot / s]
    }
}

fn x_sin(x: f64) -> Derivatives {
    let (s, c) = x.sin_cos();
    [x * s, s + x * c, 2. * c - x * s]
}

fn smooth_abs(x: f64, epsilon: f64) -> Derivatives {
    let f = x.hypot(epsilon);
    [f, x / f, (epsilon / f).powi(2) / f]
}

#[derive(Default)]
struct Local {
    value: f64,
    g: [f64; 2],
    h: [f64; 3], // 00, 01, 11
}

impl Local {
    // Add w f(a·theta) g(b·theta), with each derivative evaluated
    // at the current linear argument. Apply the chain/product rules.
    fn add(&mut self, w: f64, f: Derivatives, a: [f64; 2], g: Derivatives, b: [f64; 2]) {
        self.value += w * f[0] * g[0];
        for i in 0..2 {
            self.g[i] += w * (f[1] * a[i] * g[0] + f[0] * g[1] * b[i]);
        }
        for (k, (i, j)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
            self.h[k] += w
                * (f[2] * a[i] * a[j] * g[0]
                    + f[1] * g[1] * (a[i] * b[j] + a[j] * b[i])
                    + f[0] * g[2] * b[i] * b[j]);
        }
    }
}

fn local(a: f64, b: f64, d: f64, objective: BiarcObjective, scale: f64, epsilon: f64) -> Local {
    let beta = (a - b) * 0.25;
    let u = (3. * a + b) * 0.25;
    let v = (a + 3. * b) * 0.25;
    let (s, c) = beta.sin_cos();
    let mut out = Local::default();
    let beta_gradient = [0.25, -0.25];
    for (x, grad) in [(u, [0.75, 0.25]), (v, [0.25, 0.75])] {
        match objective {
            BiarcObjective::Length => {
                let sec = 1. / c;
                let tan = s / c;
                out.add(
                    0.5 * (d / scale),
                    [sec, sec * tan, sec * (1. + 2. * tan * tan)],
                    beta_gradient,
                    inverse_sinc(x),
                    grad,
                );
            }
            BiarcObjective::AbsoluteCurvature => {
                out.add(2., [1., 0., 0.], [0., 0.], smooth_abs(x, epsilon), grad);
            }
            BiarcObjective::BendingEnergy => {
                out.add(8. * (scale / d), [c, -s, -c], beta_gradient, x_sin(x), grad);
            }
        }
    }
    out
}

struct System {
    value: f64,
    g: Vec<f64>,
    diag: Vec<f64>,
    off: Vec<f64>,
    corner: f64, // coupling between first and last periodic knots
}

fn evaluate(
    theta: &[f64],
    chords: &[Chord],
    objective: BiarcObjective,
    scale: f64,
    epsilon: f64,
    winding: Option<f64>,
) -> System {
    let n = theta.len();
    let mut out = System {
        value: 0.,
        g: vec![0.; n],
        diag: vec![0.; n],
        off: vec![0.; n - 1],
        corner: 0.,
    };
    let mut compensation = 0.;
    for (i, &(d, w)) in chords.iter().enumerate() {
        let j = (i + 1) % n;
        let theta_end = if j == 0 {
            theta[0] + winding.unwrap_or(0.)
        } else {
            theta[j]
        };
        let term = local(theta[i] - w, theta_end - w, d, objective, scale, epsilon);
        // Compensated sum prevents long splines from losing the tiny
        // objective decreases near convergence.
        let corrected = term.value - compensation;
        let sum = out.value + corrected;
        compensation = (sum - out.value) - corrected;
        out.value = sum;
        out.g[i] += term.g[0];
        out.g[j] += term.g[1];
        out.diag[i] += term.h[0];
        if j == 0 {
            out.corner += term.h[1];
        } else {
            out.off[i] += term.h[1];
        }
        out.diag[j] += term.h[2];
    }
    out
}

// Damped LDL^T of the tridiagonal Hessian on free variables.
// Active variables disconnect their neighboring blocks.
fn tridiagonal_solve(
    diag: &[f64],
    off: &[f64],
    rhs: &[f64],
    active: &[bool],
    damping: f64,
) -> Option<Vec<f64>> {
    let n = active.len();
    let mut piv = vec![0.; n];
    let mut sub = vec![0.; n - 1];
    let mut x = vec![0.; n];
    for i in 0..n {
        if active[i] {
            piv[i] = 1.;
            continue;
        }
        piv[i] = diag[i] + damping;
        x[i] = rhs[i];
        if i > 0 && !active[i - 1] {
            sub[i - 1] = off[i - 1] / piv[i - 1];
            piv[i] -= sub[i - 1] * off[i - 1];
            x[i] -= sub[i - 1] * x[i - 1];
        }
        if !piv[i].is_finite() || piv[i] <= 0. {
            return None;
        }
    }
    for i in (0..n).rev() {
        x[i] /= piv[i];
        if i + 1 < n {
            x[i] -= sub[i] * x[i + 1];
        }
    }
    Some(x)
}

fn direction(sys: &System, active: &[bool], damping: f64) -> Option<Vec<f64>> {
    let rhs: Vec<_> = sys.g.iter().map(|g| -g).collect();
    let n = active.len();
    if sys.corner == 0. || active[0] || active[n - 1] {
        return tridiagonal_solve(&sys.diag, &sys.off, &rhs, active, damping);
    }
    // Border the cyclic tridiagonal system at knot zero. With
    // A = [a c^T; c B], eliminate B in two ordinary banded solves.
    // The scalar Schur complement must be positive for SPD.
    let mut coupling = vec![0.; n - 1];
    coupling[0] = sys.off[0];
    coupling[n - 2] = sys.corner;
    let solve =
        |r: &[f64]| tridiagonal_solve(&sys.diag[1..], &sys.off[1..], r, &active[1..], damping);
    let y = solve(&rhs[1..])?;
    let z = solve(&coupling)?;
    let dot = |x: &[f64]| coupling.iter().zip(x).map(|(a, b)| a * b).sum::<f64>();
    let schur = sys.diag[0] + damping - dot(&z);
    if schur <= 0. || !schur.is_finite() {
        return None;
    }
    let first = (rhs[0] - dot(&y)) / schur;
    Some(
        std::iter::once(first)
            .chain(y.into_iter().zip(z).map(|(y, z)| y - z * first))
            .collect(),
    )
}

fn projected_norm(theta: &[f64], bounds: &[Bounds], gradient: &[f64]) -> f64 {
    theta
        .iter()
        .zip(bounds)
        .zip(gradient)
        .filter(|&((&t, &(lo, hi)), &g)| !((t <= lo && g >= 0.) || (t >= hi && g <= 0.)))
        .map(|(_, g)| g.abs())
        .fold(0., f64::max)
}

fn optimize(
    theta: &mut Vec<f64>,
    chords: &[Chord],
    bounds: &[Bounds],
    objective: BiarcObjective,
    scale: f64,
    epsilon: f64,
    winding: Option<f64>,
) -> Result<(), Error> {
    let mut sys = evaluate(theta, chords, objective, scale, epsilon, winding);
    for _ in 0..200 {
        let active: Vec<_> = theta
            .iter()
            .zip(bounds)
            .zip(&sys.g)
            .map(|((&t, &(lo, hi)), &g)| (t <= lo && g >= 0.) || (t >= hi && g <= 0.))
            .collect();
        let norm = sys
            .g
            .iter()
            .zip(&active)
            .filter(|&(_, a)| !a)
            .map(|(g, _)| g.abs())
            .fold(0., f64::max);
        if norm <= 2e-8 {
            return Ok(());
        }
        if !sys.value.is_finite() || !norm.is_finite() {
            return Err(Error::NumericalRange);
        }
        let hscale = sys.diag.iter().map(|d| d.abs()).fold(1., f64::max);
        let mut damping = 0.;
        let mut next = None;
        // A positive-definite Newton model is preferred; damping also
        // handles nonconvex energy and the nearly flat P2 objective.
        for _ in 0..18 {
            if let Some(dir) = direction(&sys, &active, damping) {
                let mut step = 1.;
                for _ in 0..48 {
                    let trial: Vec<_> = theta
                        .iter()
                        .zip(&dir)
                        .zip(bounds)
                        .map(|((&t, &d), &(lo, hi))| (t + step * d).clamp(lo, hi))
                        .collect();
                    let slope: f64 = trial
                        .iter()
                        .zip(theta.iter())
                        .zip(&sys.g)
                        .map(|((&r, &t), &g)| g * (r - t))
                        .sum();
                    if slope < 0. {
                        let candidate =
                            evaluate(&trial, chords, objective, scale, epsilon, winding);
                        let change = candidate.value - sys.value;
                        let roundoff = 32. * f64::EPSILON * sys.value.abs();
                        // When function values round to the same number,
                        // require actual improvement in the KKT residual.
                        let improves_stationarity = change.abs() <= roundoff
                            && projected_norm(&trial, bounds, &candidate.g) < 0.75 * norm;
                        if (change < -roundoff && change <= 1e-4 * slope) || improves_stationarity {
                            next = Some((trial, candidate));
                            break;
                        }
                    }
                    step *= 0.5;
                }
            }
            if next.is_some() {
                break;
            }
            damping = if damping == 0. {
                hscale * 1e-8
            } else {
                damping * 10.
            };
        }
        if let Some((trial, candidate)) = next {
            *theta = trial;
            sys = candidate;
        } else {
            return if norm < 1e-6 {
                Ok(())
            } else {
                Err(Error::NoConvergence)
            };
        }
    }
    Err(Error::NoConvergence)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cyclic_newton_system_with_active_knots() {
        let sys = System {
            value: 0.,
            g: vec![1., -2., 3., -4.],
            diag: vec![5., 4., 6., 5.],
            off: vec![1., -0.5, 2.],
            corner: -1.5,
        };
        let damping = 0.2;
        for mask in 0..16 {
            let active: Vec<_> = (0..4).map(|i| mask & (1 << i) != 0).collect();
            let step = direction(&sys, &active, damping).unwrap();
            for i in 0..4 {
                if active[i] {
                    assert_eq!(step[i], 0.);
                    continue;
                }
                let mut residual = sys.g[i] + (sys.diag[i] + damping) * step[i];
                residual += if i == 0 {
                    sys.corner * step[3]
                } else {
                    sys.off[i - 1] * step[i - 1]
                };
                residual += if i == 3 {
                    sys.corner * step[0]
                } else {
                    sys.off[i] * step[i + 1]
                };
                assert!(residual.abs() < 1e-12);
            }
        }
    }

    #[test]
    fn analytic_local_derivatives() {
        for objective in [
            BiarcObjective::Length,
            BiarcObjective::AbsoluteCurvature,
            BiarcObjective::BendingEnergy,
        ] {
            for (a, b) in [
                (0., 0.),
                (0.001, -0.002),
                (0.4, -0.7),
                (-1.4, 1.1),
                (2.8, -2.6),
            ] {
                let step = 1e-5;
                let eval = |a, b| local(a, b, 2., objective, 1., 0.02);
                let center = eval(a, b);
                for (i, (plus, minus)) in [
                    (eval(a + step, b), eval(a - step, b)),
                    (eval(a, b + step), eval(a, b - step)),
                ]
                .into_iter()
                .enumerate()
                {
                    let fd = (plus.value - minus.value) / (2. * step);
                    assert!((fd - center.g[i]).abs() < 1e-6 * (1. + fd.abs()));
                    for j in 0..2 {
                        let fd = (plus.g[j] - minus.g[j]) / (2. * step);
                        assert!((fd - center.h[i + j]).abs() < 1e-5 * (1. + fd.abs()));
                    }
                }
            }
        }
    }
}
