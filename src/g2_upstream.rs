//! Three-clothoid G² Hermite fitting from upstream G2solve3arc in
//! ClothoidG2.cc (pinned revision dafdc29a).
//! Copyright (c) 2020, Enrico Bertolazzi and Marco Frego.
//! Distributed under BSD-2-Clause; see LICENSE-UPSTREAM.
//!
//! The unknowns are the half-length of the middle clothoid and its
//! midpoint heading. This is algebraically the upstream parameterization;
//! we recover the two join curvatures from a small linear system instead
//! of expanding its inverse into fifteen precomputed coefficients.
//! Reference: <https://doi.org/10.1016/j.cam.2018.03.029>.

use crate::{
    Clothoid, CurveSample, Error, G2Curve, Pose, fit::ChordFrame, fresnel::generalized_moments,
    g2::build_profile, g2_alternatives::solve_2x2,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const POSITION_TOL: f64 = 5e-13;
const MAX_ITERATIONS: usize = 100;

#[derive(Clone, Copy)]
struct Problem {
    // Lengths normalized by half the chord. Curvatures multiplied by it.
    s0: f64,
    s1: f64,
    k0: f64,
    k1: f64,
    theta0: f64,
    theta1: f64,
}

struct Profile {
    join: [f64; 2],
    // Derivatives with respect to half-length h and midpoint heading psi.
    dh: [f64; 2],
    dpsi: [f64; 2],
}

struct Evaluation {
    f: [f64; 2],
    jac: [[f64; 2]; 2],
}

impl Problem {
    fn profile(self, h: f64, psi: f64) -> Option<Profile> {
        // Integrate the linear curvature on each side of the midpoint.
        // For join curvatures u and v:
        // (2*s0+3*h)*u+h*v=4*(psi-theta0)-2*s0*k0,
        // h*u+(3*h+2*s1)*v=4*(theta1-psi)-2*s1*k1.
        let matrix = [[2. * self.s0 + 3. * h, h], [h, 3. * h + 2. * self.s1]];
        let join = solve_2x2(
            matrix,
            [
                4. * (psi - self.theta0) - 2. * self.s0 * self.k0,
                4. * (self.theta1 - psi) - 2. * self.s1 * self.k1,
            ],
        )?;
        let [u, v] = join;
        let dh = solve_2x2(matrix, [-3. * u - v, -u - 3. * v])?;
        let dpsi = solve_2x2(matrix, [4., -4.])?;
        Some(Profile { join, dh, dpsi })
    }

    fn evaluate(self, [h, psi]: [f64; 2]) -> Option<Evaluation> {
        let p = self.profile(h, psi)?;
        let [u, v] = p.join;
        // Phases of the first/last arcs (last integrated backwards
        // from the final endpoint), and both halves of the middle.
        let a0 = self.s0 * (u - self.k0);
        let a1 = self.s1 * (self.k1 - v);
        let am = 0.5 * h * (v - u);
        let bm = 0.5 * h * (u + v);
        let m0 = generalized_moments(a0, self.s0 * self.k0, self.theta0).ok()?;
        let m1 = generalized_moments(a1, -self.s1 * self.k1, self.theta1).ok()?;
        let mp = generalized_moments(am, bm, psi).ok()?;
        let mm = generalized_moments(am, -bm, psi).ok()?;
        let mid = [mp[0].cos + mm[0].cos, mp[0].sin + mm[0].sin];
        let f = [
            self.s0 * m0[0].cos + self.s1 * m1[0].cos + h * mid[0] - 2.,
            self.s0 * m0[0].sin + self.s1 * m1[0].sin + h * mid[1],
        ];
        let mut jac = [[0.; 2]; 2];
        for (j, [du, dv]) in [p.dh, p.dpsi].into_iter().enumerate() {
            let dh = if j == 0 { 1. } else { 0. };
            let dpsi = if j == 1 { 1. } else { 0. };
            let da0 = self.s0 * du;
            let da1 = -self.s1 * dv;
            let dam = 0.5 * (dh * (v - u) + h * (dv - du));
            let dbm = 0.5 * (dh * (u + v) + h * (du + dv));
            // dM0 = i*(M2*da/2 + M1*db + M0*dc).
            jac[0][j] = dh * mid[0]
                - 0.5 * self.s0 * m0[2].sin * da0
                - 0.5 * self.s1 * m1[2].sin * da1
                - h * (0.5 * (mp[2].sin + mm[2].sin) * dam
                    + (mp[1].sin - mm[1].sin) * dbm
                    + mid[1] * dpsi);
            jac[1][j] = dh * mid[1]
                + 0.5 * self.s0 * m0[2].cos * da0
                + 0.5 * self.s1 * m1[2].cos * da1
                + h * (0.5 * (mp[2].cos + mm[2].cos) * dam
                    + (mp[1].cos - mm[1].cos) * dbm
                    + mid[0] * dpsi);
        }
        f.iter()
            .chain(jac.iter().flatten())
            .all(|x| x.is_finite())
            .then_some(Evaluation { f, jac })
    }

    fn solve(self, mut x: [f64; 2]) -> Option<(f64, [f64; 2])> {
        for _ in 0..MAX_ITERATIONS {
            let value = self.evaluate(x)?;
            if value.f[0].hypot(value.f[1]) * 0.5 <= POSITION_TOL {
                // Upstream Newton permits signed intermediate lengths.
                // A physical Rust path must have positive final lengths.
                return (x[0] > 0.)
                    .then(|| self.profile(x[0], x[1]).map(|p| (x[0], p.join)))
                    .flatten();
            }
            let d = solve_2x2(value.jac, value.f)?;
            x[0] -= d[0];
            x[1] -= d[1];
            if !x[0].is_finite() || !x[1].is_finite() {
                return None;
            }
        }
        None
    }
}

/// Setup in the upstream standard frame (-1,0) -> (1,0).
struct Setup {
    frame: ChordFrame,
    lambda: f64,
    k0: f64,
    k1: f64,
    guess: Clothoid,
}

impl Setup {
    fn new(start: CurveSample, end: CurveSample) -> Result<Self, Error> {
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
        let guess = Clothoid::fit_g1(
            Pose::new(-1., 0., frame.phi0),
            Pose::new(1., 0., frame.phi1),
        )?;
        Ok(Self {
            frame,
            lambda,
            k0,
            k1,
            guess,
        })
    }

    // Upstream G2solve3arc::build: limit outer lengths using the G1
    // guess, requested rough angle variation/divergence, and wrap scale.
    fn outer_lengths(&self, max_turn: f64, max_divergence: f64) -> Result<[f64; 2], Error> {
        let dmax = if max_divergence <= 0. {
            PI / 8.
        } else {
            max_divergence.min(FRAC_PI_4)
        };
        let big_dmax = if max_turn <= 0. {
            PI
        } else {
            max_turn.min(TAU)
        };
        let dk = self.guess.curvature_rate().abs();
        let limit = |k: f64, g: f64| {
            let mut s = self.guess.length() / 3.;
            let t = 0.5 * (k - g).abs() / dmax;
            if t * s > 1. {
                s = t.recip();
            }
            let t = ((k + g).abs() + s * dk) / (2. * big_dmax);
            if t * s > 1. {
                s = t.recip();
            }
            s
        };
        let wrap = (self.frame.phi0 - self.frame.phi1).abs() / TAU;
        let scale = (wrap.powi(4) * FRAC_PI_2).cos().powi(3);
        Ok([
            limit(self.k0, self.guess.initial_curvature()) * scale,
            limit(self.k1, self.guess.curvature_at(self.guess.length())?) * scale,
        ])
    }

    fn fit(
        &self,
        start: CurveSample,
        end: CurveSample,
        outer: [f64; 2],
        physical: Option<[f64; 2]>,
    ) -> Result<G2Curve, Error> {
        let [s0, s1] = outer;
        if !(s0 > 0. && s1 > 0. && s0.is_finite() && s1.is_finite()) {
            return Err(Error::NumericalRange);
        }
        let h = (self.guess.length() - s0 - s1) * 0.5;
        let s = s0 + h;
        // For prescribed outer lengths the initial midpoint may lie
        // outside the guessed G1 interval. Extrapolate only its heading
        // polynomial, as upstream does.
        let psi = (self.guess.initial_curvature() + 0.5 * self.guess.curvature_rate() * s) * s
            + self.guess.start().heading;
        let problem = Problem {
            s0,
            s1,
            k0: self.k0,
            k1: self.k1,
            theta0: self.guess.start().heading,
            theta1: self.guess.heading_at(self.guess.length())?,
        };
        let (h, join) = problem.solve([h, psi]).ok_or(Error::NoConvergence)?;
        let [l0, l1] = physical.unwrap_or([s0 * self.lambda, s1 * self.lambda]);
        // Retain the exact supplied physical outer lengths, rather than
        // rounding them through normalization and de-normalization.
        let lengths = [l0, 2. * (h * self.lambda), l1];
        let joins = join.map(|k| k / self.lambda);
        build_profile(start, end, self.frame.chord, lengths, joins)
    }
}

/// Fit three clothoids with upstream's automatic outer-length heuristic.
///
/// `max_turn` and `max_divergence` are rough desired heading variations
/// in radians, not hard constraints on the result. Nonpositive values
/// select upstream defaults (π and π/8); positive inputs are clamped to
/// 2π and π/4 respectively. This function does not use the fixed-ratio
/// Rust fallback if the upstream solver fails.
pub fn fit_g2_with_angle_limits(
    start: CurveSample,
    end: CurveSample,
    max_turn: f64,
    max_divergence: f64,
) -> Result<G2Curve, Error> {
    if !max_turn.is_finite() || !max_divergence.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    let setup = Setup::new(start, end)?;
    let outer = setup.outer_lengths(max_turn, max_divergence)?;
    setup.fit(start, end, outer, None)
}

/// Fit three clothoids with prescribed first and last physical arc lengths,
/// following upstream G2solve3arc::build_fixed_length.
///
/// Both lengths must be finite and strictly positive. The middle length
/// is solved, not prescribed. No solution exists for every choice of
/// outer lengths; nonconvergent or nonpositive-middle solutions fail.
pub fn fit_g2_fixed_lengths(
    start: CurveSample,
    end: CurveSample,
    first_length: f64,
    last_length: f64,
) -> Result<G2Curve, Error> {
    for (index, l) in [(0, first_length), (2, last_length)] {
        if !l.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if l < 0. {
            return Err(Error::NegativeLength);
        }
        if l == 0. {
            return Err(Error::ZeroLengthSegment { index });
        }
    }
    let setup = Setup::new(start, end)?;
    setup.fit(
        start,
        end,
        [first_length / setup.lambda, last_length / setup.lambda],
        Some([first_length, last_length]),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn analytic_jacobian_matches_finite_differences() {
        let p = Problem {
            s0: 0.4,
            s1: 0.7,
            k0: 0.3,
            k1: -0.2,
            theta0: -0.4,
            theta1: 0.6,
        };
        let x = [0.8, 0.15];
        let e = p.evaluate(x).unwrap();
        for j in 0..2 {
            let mut a = x;
            let mut b = x;
            a[j] += 1e-5;
            b[j] -= 1e-5;
            let plus = p.evaluate(a).unwrap();
            let minus = p.evaluate(b).unwrap();
            for r in 0..2 {
                let fd = (plus.f[r] - minus.f[r]) / 2e-5;
                assert!((fd - e.jac[r][j]).abs() < 1e-9);
            }
        }
    }
}
