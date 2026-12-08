//! G1 Hermite fitting in a normalized chord frame.

use crate::{Clothoid, Error, Pose, fresnel};
use std::f64::consts::{PI, TAU};

const TOLERANCE: f64 = 2e-14;
const MAX_A: f64 = 64.0;
type Moments = [fresnel::FresnelPair; 3];

/// The frame used by both Hermite interpolators: unit chord along +x.
pub(crate) struct ChordFrame {
    pub chord: f64,
    pub phi0: f64,
    pub phi1: f64,
}

impl ChordFrame {
    pub(crate) fn new(start: Pose, end: Pose) -> Result<Self, Error> {
        if !start.is_finite() || !end.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let dx = end.position.x - start.position.x;
        let dy = end.position.y - start.position.y;
        let chord = dx.hypot(dy);
        if chord == 0.0 {
            return Err(Error::CoincidentEndpoints);
        }
        if !chord.is_finite() {
            return Err(Error::NumericalRange);
        }
        let direction = dy.atan2(dx);
        Ok(Self {
            chord,
            phi0: canonical_angle(start.heading, direction),
            phi1: canonical_angle(end.heading, direction),
        })
    }

    /// If both tangents point backwards and straddle the angle branch cut,
    /// lift the end angle to the adjacent branch as another candidate.
    pub(crate) fn adjacent_delta(&self) -> Option<f64> {
        if self.phi0.abs() > 0.75 * PI
            && self.phi1.abs() > 0.75 * PI
            && self.phi0.signum() != self.phi1.signum()
        {
            let delta = self.phi1 - self.phi0;
            Some(delta - delta.signum() * TAU)
        } else {
            None
        }
    }
}

pub(crate) fn fit_g1(start: Pose, end: Pose) -> Result<Clothoid, Error> {
    let frame = ChordFrame::new(start, end)?;
    let (delta, root) = select_root(&frame)?;
    fit_selected(start, end, &frame, delta, root)
}

fn fit_selected(
    start: Pose,
    end: Pose,
    frame: &ChordFrame,
    delta: f64,
    root: Root,
) -> Result<Clothoid, Error> {
    let length = frame.chord / root.longitudinal;
    let k0 = (delta - root.a) / length;
    let dk = (2.0 * root.a / length) / length;
    if !length.is_finite() || !k0.is_finite() || !dk.is_finite() || length == 0.0 {
        return Err(Error::NumericalRange);
    }
    let curve = Clothoid::new(start, k0, dk, length)?;
    let sample = curve.end()?;
    let error_x = (sample.pose.position.x - end.position.x) / frame.chord;
    let error_y = (sample.pose.position.y - end.position.y) / frame.chord;
    if error_x.hypot(error_y) > 1e-11
        || relative_angle(sample.pose.heading, end.heading).abs() > 1e-11
    {
        return Err(Error::NumericalRange);
    }
    Ok(curve)
}

fn select_root(frame: &ChordFrame) -> Result<(f64, Root), Error> {
    let delta = frame.phi1 - frame.phi0;
    let mut best = solve_branch(frame.phi0, delta).map(|root| (delta, root));

    // The principal chord-relative lifts usually determine the desired
    // branch. When both tangents point backward across the ±π seam, compare
    // the neighboring lift instead of creating an almost closed, huge loop.
    if let Some(alternate) = frame.adjacent_delta()
        && let Some(root) = solve_branch(frame.phi0, alternate)
        && best.is_none_or(|(_, current)| root.longitudinal > current.longitudinal)
    {
        best = Some((alternate, root));
    }

    best.ok_or(Error::NoConvergence)
}

#[derive(Clone, Copy)]
struct Root {
    a: f64,
    longitudinal: f64,
    moments: Moments,
}

/// Dimensionless endpoint curvatures (curvature times chord length) and
/// their derivatives with respect to the two tangent headings.
pub(crate) struct CurvatureJet {
    pub kappa: [f64; 2],
    pub jac: [[f64; 2]; 2],
    /// Arc length divided by chord length, and heading derivatives.
    pub length: f64,
    pub length_jac: [f64; 2],
}

pub(crate) fn g1_curvature_jet(
    theta0: f64,
    theta1: f64,
    direction: f64,
) -> Result<CurvatureJet, Error> {
    let frame = ChordFrame {
        chord: 1.0,
        phi0: canonical_angle(theta0, direction),
        phi1: canonical_angle(theta1, direction),
    };
    let (delta, root) = select_root(&frame)?;
    let m = root.moments;
    let g_a = m[2].cos - m[1].cos;
    if g_a.abs() <= 1e-12 {
        return Err(Error::NoConvergence);
    }
    // Differentiate the implicit G1 lateral-displacement equation.
    // phi(t) = (1-t)*phi0 + t*phi1 + A*(t²-t).
    let d_a = [-(m[0].cos - m[1].cos) / g_a, -m[1].cos / g_a];
    let h = m[0].cos;
    let mut jac = [[0.0; 2]; 2];
    let mut length_jac = [0.; 2];
    let p = [delta - root.a, delta + root.a];
    for (j, da) in d_a.into_iter().enumerate() {
        let d_delta = if j == 0 { -1.0 } else { 1.0 };
        let sine_term = if j == 0 {
            m[0].sin - m[1].sin
        } else {
            m[1].sin
        };
        let dh = -(sine_term + da * (m[2].sin - m[1].sin));
        jac[0][j] = (d_delta - da) * h + p[0] * dh;
        jac[1][j] = (d_delta + da) * h + p[1] * dh;
        length_jac[j] = -(dh / h) / h;
    }
    Ok(CurvatureJet {
        kappa: [p[0] * h, p[1] * h],
        jac,
        length: h.recip(),
        length_jac,
    })
}

fn moments(a: f64, phi0: f64, delta: f64) -> Option<Moments> {
    fresnel::integrate::<3>(a, delta - a, phi0).ok()
}

fn root_if_valid(a: f64, value: &Moments) -> Option<Root> {
    let longitudinal = value[0].cos;
    if longitudinal > 1e-10 && value[0].sin.abs() <= TOLERANCE.min(1e-12 * longitudinal) {
        Some(Root {
            a,
            longitudinal,
            moments: *value,
        })
    } else {
        None
    }
}

fn solve_branch(phi0: f64, delta: f64) -> Option<Root> {
    // With t=s/L, heading is phi0 + (delta-A)t + A*t².
    // Linearizing sin gives A=3*(phi0+phi1).
    let seed = 3.0 * (2.0 * phi0 + delta);
    newton(seed, phi0, delta).or_else(|| bracketed(phi0, delta))
}

/// Fast damped Newton path for ordinary configurations.
fn newton(mut a: f64, phi0: f64, delta: f64) -> Option<Root> {
    let mut value = moments(a, phi0, delta)?;
    for _ in 0..32 {
        if let Some(root) = root_if_valid(a, &value) {
            return Some(root);
        }
        let derivative = value[2].cos - value[1].cos;
        if derivative.abs() <= f64::EPSILON {
            return None;
        }
        let mut step = (-value[0].sin / derivative).clamp(-16.0, 16.0);
        let mut accepted = false;
        for _ in 0..16 {
            let candidate = a + step;
            if candidate.abs() <= MAX_A
                && let Some(next) = moments(candidate, phi0, delta)
                && next[0].sin.abs() < value[0].sin.abs()
            {
                a = candidate;
                value = next;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            return None;
        }
    }
    None
}

/// Bounded fallback: bracket sign-changing roots and use safeguarded
/// Newton/bisection. Of the valid roots found, prefer the shorter curve.
/// The search does not claim a globally shortest solution.
fn bracketed(phi0: f64, delta: f64) -> Option<Root> {
    let mut best: Option<Root> = None;
    let mut lo = -MAX_A;
    let mut f_lo = moments(lo, phi0, delta)?[0].sin;
    for i in 1..=256 {
        let hi = -MAX_A + i as f64 * 0.5;
        let f_hi = moments(hi, phi0, delta)?[0].sin;
        if f_lo.signum() != f_hi.signum()
            && let Some(root) = solve_bracket(lo, hi, f_lo, phi0, delta)
            && best.is_none_or(|current| root.longitudinal > current.longitudinal)
        {
            best = Some(root);
        }
        lo = hi;
        f_lo = f_hi;
    }
    best
}

fn solve_bracket(mut lo: f64, mut hi: f64, mut f_lo: f64, phi0: f64, delta: f64) -> Option<Root> {
    let mut a = (lo + hi) * 0.5;
    for _ in 0..64 {
        let value = moments(a, phi0, delta)?;
        if let Some(root) = root_if_valid(a, &value) {
            return Some(root);
        }
        let f = value[0].sin;
        if f == 0.0 {
            return None; // root points backward
        }
        if f.signum() == f_lo.signum() {
            lo = a;
            f_lo = f;
        } else {
            hi = a;
        }
        let derivative = value[2].cos - value[1].cos;
        let candidate = a - f / derivative;
        let midpoint = (lo + hi) * 0.5;
        // Keep Newton steps away from the bracket edges; otherwise bisect.
        let margin = (hi - lo) * 0.1;
        let next = if candidate > lo + margin && candidate < hi - margin {
            candidate
        } else {
            midpoint
        };
        if next == a {
            return None;
        }
        a = next;
    }
    None
}

pub(crate) fn relative_angle(heading: f64, direction: f64) -> f64 {
    let (s, c) = heading.sin_cos();
    let (sd, cd) = direction.sin_cos();
    (s * cd - c * sd).atan2(c * cd + s * sd)
}

fn canonical_angle(heading: f64, direction: f64) -> f64 {
    let angle = relative_angle(heading, direction);
    // Exact opposite directions may round to either sign of π.
    if (angle.abs() - PI).abs() <= 8.0 * f64::EPSILON {
        PI
    } else {
        angle
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bracket_search_finds_a_forward_root() {
        for (phi0, delta) in [(0.2, -0.7), (2.8, -5.4), (PI, 0.0), (-PI, 0.0)] {
            let root = bracketed(phi0, delta).unwrap();
            let value = moments(root.a, phi0, delta).unwrap();
            assert!(value[0].cos > 0.0);
            assert!(value[0].sin.abs() < 2e-14);
        }
    }
    #[test]
    fn implicit_curvature_jacobian_agrees_with_finite_difference() {
        let theta = [-0.4, 0.65];
        let chord_direction = 0.15;
        let jet = g1_curvature_jet(theta[0], theta[1], chord_direction).unwrap();
        let h = 1e-5;
        for (j, (da, db)) in [(h, 0.0), (0.0, h)].into_iter().enumerate() {
            let plus = g1_curvature_jet(theta[0] + da, theta[1] + db, chord_direction).unwrap();
            let minus = g1_curvature_jet(theta[0] - da, theta[1] - db, chord_direction).unwrap();
            for (i, row) in jet.jac.iter().enumerate() {
                let derivative = (plus.kappa[i] - minus.kappa[i]) / (2.0 * h);
                assert!((derivative - row[j]).abs() < 1e-8);
            }
            let dl = (plus.length - minus.length) / (2. * h);
            assert!((dl - jet.length_jac[j]).abs() < 1e-9);
        }
    }
}

/// First and second derivatives of a scalar fit parameter with respect
/// to the initial and final endpoint headings, holding positions fixed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitParameterDerivatives {
    pub gradient: [f64; 2],
    pub hessian: [[f64; 2]; 2],
}

/// A G¹ fit and analytic heading sensitivities of its physical
/// length, initial curvature and curvature rate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct G1FitDerivatives {
    pub curve: Clothoid,
    pub length: FitParameterDerivatives,
    pub initial_curvature: FitParameterDerivatives,
    pub curvature_rate: FitParameterDerivatives,
    /// Derivatives of A = dk L², the quadratic phase coefficient
    /// in the generalized Fresnel convention A t²/2 + B t + C.
    pub phase_quadratic: FitParameterDerivatives,
    /// Derivatives of B = k0 L, the linear phase coefficient.
    pub phase_linear: FitParameterDerivatives,
}

impl Clothoid {
    /// Fit G¹ Hermite data and evaluate first and second derivatives
    /// on the selected smooth angle branch. At a branch switch these
    /// derivatives need not describe the neighboring branch.
    pub fn fit_g1_with_derivatives(start: Pose, end: Pose) -> Result<G1FitDerivatives, Error> {
        let frame = ChordFrame::new(start, end)?;
        let (delta, root) = select_root(&frame)?;
        let curve = fit_selected(start, end, &frame, delta, root)?;
        // The normalized G1 root is restricted to |A|<=64. Thus
        // all five moments can use the bounded quadrature regime.
        let b = delta - root.a;
        if b.abs().max((delta + root.a).abs()) > 128. {
            return Err(Error::NumericalRange);
        }
        let m = fresnel::integrate::<5>(root.a, b, frame.phi0)?;
        let ga = m[2].cos - m[1].cos;
        if ga.abs() <= 1e-12 {
            return Err(Error::NoConvergence);
        }
        let a_grad = [-(m[0].cos - m[1].cos) / ga, -m[1].cos / ga];
        // Polynomial coefficients of p_i(t) = r_i(t) + A_i(t²-t).
        let phase = [
            [1., -1. - a_grad[0], a_grad[0]],
            [0., 1. - a_grad[1], a_grad[1]],
        ];
        let mut a_hess = [[0.; 2]; 2];
        let h = m[0].cos;
        let h_grad = phase.map(|p| -p.iter().zip(&m).map(|(p, m)| p * m.sin).sum::<f64>());
        let mut h_hess = [[0.; 2]; 2];
        for i in 0..2 {
            for j in i..2 {
                let mut product = [0.; 5];
                for (r, &x) in phase[i].iter().enumerate() {
                    for (s, &y) in phase[j].iter().enumerate() {
                        product[r + s] += x * y;
                    }
                }
                let sine = product.iter().zip(&m).map(|(p, m)| p * m.sin).sum::<f64>();
                let cosine = product.iter().zip(&m).map(|(p, m)| p * m.cos).sum::<f64>();
                a_hess[i][j] = sine / ga;
                a_hess[j][i] = a_hess[i][j];
                h_hess[i][j] = -cosine - a_hess[i][j] * (m[2].sin - m[1].sin);
                h_hess[j][i] = h_hess[i][j];
            }
        }
        let mut length = FitParameterDerivatives {
            gradient: [0.; 2],
            hessian: [[0.; 2]; 2],
        };
        let mut k = length;
        let mut dk = length;
        let d = frame.chord;
        let p = delta - root.a;
        let p_grad = [-1. - a_grad[0], 1. - a_grad[1]];
        for i in 0..2 {
            length.gradient[i] = (-h_grad[i] / h) * curve.length();
            k.gradient[i] = (p_grad[i] * h + p * h_grad[i]) / d;
            dk.gradient[i] = ((2. * (a_grad[i] * h + 2. * root.a * h_grad[i]) * h) / d) / d;
            for j in 0..2 {
                length.hessian[i][j] =
                    (2. * (h_grad[i] / h) * (h_grad[j] / h) - h_hess[i][j] / h) * curve.length();
                k.hessian[i][j] = (-a_hess[i][j] * h
                    + p_grad[i] * h_grad[j]
                    + p_grad[j] * h_grad[i]
                    + p * h_hess[i][j])
                    / d;
                dk.hessian[i][j] = (2.
                    * (a_hess[i][j] * h * h
                        + 2. * h * (a_grad[i] * h_grad[j] + a_grad[j] * h_grad[i])
                        + 2. * root.a * (h_grad[i] * h_grad[j] + h * h_hess[i][j]))
                    / d)
                    / d;
            }
        }
        let phase_quadratic = FitParameterDerivatives {
            gradient: a_grad.map(|x| 2. * x),
            hessian: a_hess.map(|row| row.map(|x| 2. * x)),
        };
        let phase_linear = FitParameterDerivatives {
            gradient: p_grad,
            hessian: a_hess.map(|row| row.map(|x| -x)),
        };
        if [length, k, dk, phase_quadratic, phase_linear]
            .iter()
            .any(|p| {
                p.gradient
                    .iter()
                    .chain(p.hessian.iter().flatten())
                    .any(|x| !x.is_finite())
            })
        {
            return Err(Error::NumericalRange);
        }
        Ok(G1FitDerivatives {
            curve,
            length,
            initial_curvature: k,
            curvature_rate: dk,
            phase_quadratic,
            phase_linear,
        })
    }
}
