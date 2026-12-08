//! Local red-black G¹ refitting, following upstream smooth_quasi_G2.
//! Upstream ClothoidList.cc: copyright (c) 2020, Enrico Bertolazzi and
//! Marco Frego, BSD-2-Clause; see LICENSE-UPSTREAM.

use crate::{Clothoid, CompositeCurve, Continuity, Error, Pose, fit::g1_curvature_jet};

/// Result of a bounded quasi-G² smoothing operation.
#[derive(Debug, Clone, PartialEq)]
pub struct SmoothingResult {
    /// Smoothed list, preserving knot positions and open endpoint tangents.
    pub curve: CompositeCurve,
    /// Number of completed sweeps.
    pub iterations: usize,
    /// Maximum absolute curvature jump after the final sweep.
    pub max_curvature_jump: f64,
    /// Whether the requested absolute curvature tolerance was reached.
    pub converged: bool,
}

impl CompositeCurve {
    /// Reduce curvature jumps by refitting pairs of neighboring clothoids.
    ///
    /// This is the local red-black sweep of upstream `smooth_quasi_G2`,
    /// using analytic G¹ curvature derivatives for each scalar solve.
    /// A G¹-closed input also smooths its closing join. A budget of zero
    /// reports the original residual. The result is always validated as
    /// G¹, even if the requested tolerance was not reached.
    pub fn smooth_quasi_g2(
        &self,
        max_iterations: usize,
        tolerance: f64,
    ) -> Result<SmoothingResult, Error> {
        crate::query::check_tolerance(tolerance)?;
        if self.continuity() < Continuity::G1 {
            Self::new(self.segments().iter().copied(), Continuity::G1)?;
        }
        let closed = self.is_closed(Continuity::G1)?;
        let mut segments = self.segments().to_vec();
        let n = segments.len();
        let mut points: Vec<_> = segments.iter().map(|c| c.start().position).collect();
        points.push(if closed {
            points[0]
        } else {
            self.end()?.pose.position
        });
        let mut jump = max_jump(&segments, closed)?;
        let mut iterations = 0;
        while iterations < max_iterations && jump > tolerance {
            for parity in [1, 2] {
                for i in (parity..n).step_by(2) {
                    smooth_pair(&mut segments, &points, i - 1, i)?;
                }
            }
            if closed && n > 1 {
                smooth_pair(&mut segments, &points, n - 1, 0)?;
            }
            iterations += 1;
            jump = max_jump(&segments, closed)?;
        }
        Ok(SmoothingResult {
            curve: Self::new(segments, Continuity::G1)?,
            iterations,
            max_curvature_jump: jump,
            converged: jump <= tolerance,
        })
    }
}

fn max_jump(segments: &[Clothoid], closed: bool) -> Result<f64, Error> {
    let mut jump: f64 = 0.;
    for i in 0..segments.len() - usize::from(!closed) {
        let left = &segments[i];
        let right = &segments[(i + 1) % segments.len()];
        jump = jump.max((left.end()?.curvature - right.initial_curvature()).abs());
    }
    Ok(jump)
}

fn smooth_pair(
    segments: &mut [Clothoid],
    points: &[crate::Point],
    i: usize,
    j: usize,
) -> Result<(), Error> {
    let left = segments[i];
    let right = segments[j];
    let start = left.start();
    let knot = right.start();
    let end = Pose {
        position: points[j + 1],
        heading: right.end()?.pose.heading,
    };
    let chord = |a: Pose, b: Pose| {
        let dx = b.position.x - a.position.x;
        let dy = b.position.y - a.position.y;
        (dx.hypot(dy), dy.atan2(dx))
    };
    let (l, a) = chord(start, knot);
    let (r, b) = chord(knot, end);
    if l == 0. || r == 0. {
        return Ok(());
    }
    let scale = l.min(r);
    let (wl, wr) = (scale / l, scale / r);
    let residual = |theta| -> Result<(f64, f64), Error> {
        let left = g1_curvature_jet(start.heading, theta, a)?;
        let right = g1_curvature_jet(theta, end.heading, b)?;
        Ok((
            wl * left.kappa[1] - wr * right.kappa[0],
            wl * left.jac[1][1] - wr * right.jac[0][0],
        ))
    };
    let mut theta = knot.heading;
    let (mut f, mut df) = residual(theta)?;
    let initial = f.abs();
    for _ in 0..20 {
        if f.abs() <= 4. * f64::EPSILON || df.abs() < 1e-14 {
            break;
        }
        let mut step = (-f / df).clamp(-0.5, 0.5);
        let mut accepted = false;
        for _ in 0..12 {
            let next = theta + step;
            if let Ok((nf, nd)) = residual(next)
                && nf.abs() < f.abs()
            {
                theta = next;
                f = nf;
                df = nd;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    if f.abs() < initial {
        let knot = Pose {
            heading: theta,
            ..knot
        };
        let a = Clothoid::fit_g1(start, knot)?;
        let b = Clothoid::fit_g1(knot, end)?;
        segments[i] = a;
        segments[j] = b;
    }
    Ok(())
}
