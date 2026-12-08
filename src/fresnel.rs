//! Generalized Fresnel integrals and their first two polynomial moments.
//!
//! The public functions use the phase `a*t²/2 + b*t + c`, matching the
//! convention used in clothoid geometry and the upstream Clothoids API.
//!
//! The evaluator switches between a small-phase Taylor expansion, bounded
//! canonical polynomial primitives, Gauss–Legendre quadrature, and
//! asymptotic endpoint expansions. In the
//! presence of a stationary point it includes the Gaussian stationary-phase
//! contribution analytically. The amount of work does not grow with the
//! number of oscillations.

use crate::Error;

/// Cosine and sine components of an integral.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct FresnelPair {
    pub cos: f64,
    pub sin: f64,
}

impl FresnelPair {
    const fn new(cos: f64, sin: f64) -> Self {
        Self { cos, sin }
    }

    fn cis(phase: f64) -> Self {
        let (sin, cos) = phase.sin_cos();
        Self::new(cos, sin)
    }

    fn scale(self, factor: f64) -> Self {
        Self::new(self.cos * factor, self.sin * factor)
    }

    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.cos * rhs.cos - self.sin * rhs.sin,
            self.cos * rhs.sin + self.sin * rhs.cos,
        )
    }

    fn add(self, rhs: Self) -> Self {
        Self::new(self.cos + rhs.cos, self.sin + rhs.sin)
    }

    fn sub(self, rhs: Self) -> Self {
        Self::new(self.cos - rhs.cos, self.sin - rhs.sin)
    }

    fn minus_i(self) -> Self {
        Self::new(self.sin, -self.cos)
    }
}

/// Compute ∫₀¹ cos(a t²/2 + b t + c) dt and its sine counterpart.
///
/// Inputs must be finite, with `|a|/2 <= 1e15` and `|b| <= 1e15`.
/// Accuracy is primarily absolute: relative accuracy can deteriorate when
/// an integral is close to zero.
///
/// ```
/// use clothoid::fresnel::generalized;
/// use std::f64::consts::PI;
/// let v = generalized(PI, 0.0, 0.0)?;
/// assert!((v.cos - 0.7798934003768228).abs() < 1e-14);
/// # Ok::<(), clothoid::Error>(())
/// ```
pub fn generalized(a: f64, b: f64, c: f64) -> Result<FresnelPair, Error> {
    Ok(integrate::<1>(0.5 * a, b, c)?[0])
}

/// Compute moments k = 0, 1, 2 of the cosine and sine integrals,
/// i.e. ∫₀¹ tᵏ exp(i(a t²/2 + b t + c)) dt.
///
/// The same input range and accuracy considerations as [generalized] apply.
/// Moment 1 gives the derivative with respect to b after multiplication by
/// i; half of moment 2 gives the derivative with respect to a after
/// multiplication by i.
pub fn generalized_moments(a: f64, b: f64, c: f64) -> Result<[FresnelPair; 3], Error> {
    integrate::<3>(0.5 * a, b, c)
}

// Internally q is the coefficient of t² (half of public a). N is either
// 1 (position only) or 3 (including moments). N=5 is used only
// for the bounded G1 fit phase in the quadrature/small-phase regimes.
pub(crate) fn integrate<const N: usize>(q: f64, b: f64, c: f64) -> Result<[FresnelPair; N], Error> {
    if !q.is_finite() || !b.is_finite() || !c.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    if q.abs() > 1e15 || b.abs() > 1e15 {
        return Err(Error::NumericalRange);
    }

    let mut values = if q.abs() + b.abs() <= 1e-4 {
        small_phase::<N>(q, b)
    } else if q == 0.0 && N == 1 {
        let half = 0.5 * b;
        let mut result = [FresnelPair::default(); N];
        let phase = FresnelPair::cis(half);
        result[0] = phase.scale(phase.sin / half);
        result
    } else {
        let d1 = 2.0_f64.mul_add(q, b);
        let max_rate = b.abs().max(d1.abs());
        if max_rate <= 128.0 {
            // For a well-conditioned completed square, the canonical
            // primitive avoids dozens of trigonometric evaluations.
            if N == 1
                && q.abs() >= 0.5
                && b.abs() <= 4.0 * q.abs() + 2.0
                && max_rate < 14.0 * q.abs().sqrt()
            {
                let mut result = [FresnelPair::default(); N];
                result[0] = canonical_difference(q, b, d1);
                result
            } else {
                quadrature::<N>(q, b)
            }
        } else if N <= 3 {
            oscillatory::<N>(q, b, d1)
        } else {
            return Err(Error::NumericalRange);
        }
    };

    // Rotate separately, so even a very large constant phase does not
    // erase the smaller variable phase through floating-point addition.
    if c != 0.0 {
        let rotation = FresnelPair::cis(c);
        for value in &mut values {
            *value = rotation.mul(*value);
        }
    }
    Ok(values)
}

/// Taylor expansion through cubic order; the omitted term is bounded by
/// (|q|+|b|)^4/24 <= 4.2e-18 in this regime.
fn small_phase<const N: usize>(q: f64, b: f64) -> [FresnelPair; N] {
    std::array::from_fn(|k| {
        let k = k as f64;
        let re = 1.0 / (k + 1.0)
            - 0.5 * (b * b / (k + 3.0) + 2.0 * b * q / (k + 4.0) + q * q / (k + 5.0));
        let im = b / (k + 2.0) + q / (k + 3.0)
            - (b * b * b / (k + 4.0)
                + 3.0 * b * b * q / (k + 5.0)
                + 3.0 * b * q * q / (k + 6.0)
                + q * q * q / (k + 7.0))
                / 6.0;
        FresnelPair::new(re, im)
    })
}

// Positive nodes and weights of the 8-, 12- and 16-point Gauss–Legendre rules.
const GL8: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
];
const GL12: [(f64, f64); 6] = [
    (0.125_233_408_511_468_9, 0.249_147_045_813_402_85),
    (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
    (0.587_317_954_286_617_5, 0.203_167_426_723_065_92),
    (0.769_902_674_194_304_7, 0.160_078_328_543_346_22),
    (0.904_117_256_370_474_9, 0.106_939_325_995_318_43),
    (0.981_560_634_246_719_2, 0.047_175_336_386_511_83),
];
const GL16: [(f64, f64); 8] = [
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_6),
    (0.458_016_777_657_227_4, 0.169_156_519_395_002_54),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_73),
    (0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_78),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_89),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_095),
];

fn quadrature<const N: usize>(q: f64, b: f64) -> [FresnelPair; N] {
    let rate = b.abs().max(2.0_f64.mul_add(q, b).abs());
    let (nodes, panels): (&[(f64, f64)], usize) = if rate <= 0.5 {
        (&GL8, 1)
    } else if rate <= 4.5 {
        (&GL12, 1)
    } else {
        (&GL16, (rate / 12.0).ceil() as usize)
    };
    let half = 0.5 / panels as f64;
    let mut sum = [FresnelPair::default(); N];
    for i in 0..panels {
        let center = (2.0 * i as f64 + 1.0) * half;
        for &(node, weight) in nodes {
            for t in [center - half * node, center + half * node] {
                let e = FresnelPair::cis((q * t + b) * t).scale(weight);
                let mut power = 1.0;
                for value in &mut sum {
                    *value = value.add(e.scale(power));
                    power *= t;
                }
            }
        }
    }
    sum.map(|value| value.scale(half))
}

/// Integral from zero to u of exp(i*u²), with |u| < 7.
/// Reflection and conjugation outside this routine implement oddness
/// and the negative-quadratic phase.
fn canonical_primitive(u: f64) -> FresnelPair {
    let x = u.abs();
    let value = if x < 0.5 {
        // Integrate the sine and cosine series at the origin. Horner
        // form preserves small lateral coordinates without subtraction.
        const C: [f64; 7] = [
            1. / (479001600. * 25.),
            -1. / (3628800. * 21.),
            1. / (40320. * 17.),
            -1. / (720. * 13.),
            1. / (24. * 9.),
            -1. / (2. * 5.),
            1.,
        ];
        const S: [f64; 7] = [
            1. / (6227020800. * 27.),
            -1. / (39916800. * 23.),
            1. / (362880. * 19.),
            -1. / (5040. * 15.),
            1. / (120. * 11.),
            -1. / (6. * 7.),
            1. / 3.,
        ];
        let u2 = x * x;
        let z = u2 * u2;
        let horner = |coeffs: &[f64]| coeffs.iter().fold(0., |v, a| v * z + a);
        FresnelPair::new(x * horner(&C), x * u2 * horner(&S))
    } else {
        let index = ((2.0 * x) as usize).clamp(1, 13);
        let z = 4.0 * (x - (0.5 * index as f64 + 0.25));
        let [c, s] = &crate::fresnel_polynomials::COEFFICIENTS[index - 1];
        let horner = |coeffs: &[f64]| coeffs.iter().fold(0., |v, a| v * z + a);
        FresnelPair::new(horner(c), horner(s))
    };
    value.scale(u.signum())
}

// Both endpoints are in the bounded canonical chart. Subtract first,
// so the stationary rotation and scale are applied just once.
fn canonical_difference(q: f64, b: f64, d1: f64) -> FresnelPair {
    let root = q.abs().sqrt();
    let sign = q.signum();
    let u0 = sign * b / (2. * root);
    let u1 = sign * d1 / (2. * root);
    let delta = canonical_primitive(u1).sub(canonical_primitive(u0));
    stationary_rotation(q, b)
        .mul(FresnelPair::new(delta.cos, sign * delta.sin))
        .scale(root.recip())
}

fn stationary_rotation(q: f64, b: f64) -> FresnelPair {
    let t0 = -b / (2.0 * q);
    let t0_error = (-2.0 * q).mul_add(t0, -b) / (2.0 * q);
    let hi = (0.5 * b) * t0;
    let lo = (0.5 * b).mul_add(t0, -hi) + (0.5 * b) * t0_error;
    let correction = if lo.abs() <= 1e-8 {
        FresnelPair::new(1., lo)
    } else {
        FresnelPair::cis(lo)
    };
    FresnelPair::cis(hi).mul(correction)
}

/// Asymptotic primitive at an endpoint, for polynomial weights t^k.
/// Integration by parts gives e^(i phase) * f where
/// f_0 = P/(i d), f_(n+1) = i f_n'/d, d = 2qt+b.
/// Coefficients h_j represent the real derivative expansion in P^(j);
/// the complex factor cycles through -i, 1, i, -1.
fn endpoint<const N: usize>(q: f64, d: f64, t: f64, phase: FresnelPair) -> [FresnelPair; N] {
    let inv = d.recip();
    let ratio = (2.0 * q * inv) * inv;
    if N == 1 {
        let mut h = inv;
        let (mut re, mut im) = (0., 0.);
        for n in 0..32 {
            match n % 4 {
                0 => im -= h,
                1 => re += h,
                2 => im += h,
                _ => re -= h,
            }
            h *= -((2 * n + 1) as f64) * ratio;
            if h.abs() <= 0.0625 * f64::EPSILON * inv.abs() {
                break;
            }
        }
        let mut values = [FresnelPair::default(); N];
        values[0] = phase.mul(FresnelPair::new(re, im));
        return values;
    }
    let mut h = [inv, 0.0, 0.0];
    let mut sums = [FresnelPair::default(); N];
    for n in 0..32 {
        let factor = match n % 4 {
            0 => FresnelPair::new(0.0, -1.0),
            1 => FresnelPair::new(1.0, 0.0),
            2 => FresnelPair::new(0.0, 1.0),
            _ => FresnelPair::new(-1.0, 0.0),
        };
        sums[0] = sums[0].add(factor.scale(h[0]));
        if N == 3 {
            sums[1] = sums[1].add(factor.scale(h[0] * t + h[1]));
            sums[2] = sums[2].add(factor.scale(h[0] * t * t + 2.0 * h[1] * t + 2.0 * h[2]));
        }
        let m = (2 * n + 1) as f64;
        h = [
            -m * ratio * h[0],
            h[0] * inv - (m - 1.0) * ratio * h[1],
            h[1] * inv - (m - 2.0) * ratio * h[2],
        ];
        if h.iter()
            .all(|x| x.abs() <= 0.0625 * f64::EPSILON * inv.abs())
        {
            break;
        }
    }
    sums.map(|value| phase.mul(value))
}

fn oscillatory<const N: usize>(q: f64, b: f64, d1: f64) -> [FresnelPair; N] {
    let e0 = FresnelPair::new(1.0, 0.0);
    // Do not round away a small coefficient when forming q+b.
    let e1 = FresnelPair::cis(q).mul(FresnelPair::cis(b));
    let root = q.abs().sqrt();
    let cutoff = 14.0 * root;

    // Both endpoints on the same side, safely away from a stationary
    // point: evaluate the difference of local asymptotic primitives.
    // This also handles b >> q, avoiding a catastrophic completed-square
    // phase shift or division by q in the moment recurrence.
    if b.abs() >= cutoff && d1.abs() >= cutoff && b.signum() == d1.signum() {
        let left = endpoint::<N>(q, b, 0.0, e0);
        let right = endpoint::<N>(q, d1, 1.0, e1);
        return std::array::from_fn(|k| right[k].sub(left[k]));
    }

    // The stationary point is in or near the interval and q is nonzero.
    // Write q*t²+b*t = sign(q)*u² + phase_stationary, where
    // u=(t-t0)*sqrt(|q|). Compute the stationary phase with a compensated
    // quotient and product, important when phases are very large.
    let station = stationary_rotation(q, b);
    let sign = q.signum();
    let u0 = sign * b / (2.0 * root);
    let u1 = sign * d1 / (2.0 * root);
    let half_gaussian = station
        .mul(FresnelPair::new(1.0, sign))
        .scale((std::f64::consts::PI / 8.0).sqrt() / root);

    let primitive = |u: f64, d: f64, t: f64, phase: FresnelPair| {
        if d.abs() >= cutoff {
            half_gaussian
                .scale(u.signum())
                .add(endpoint::<1>(q, d, t, phase)[0])
        } else {
            let integral = canonical_primitive(u);
            station
                .mul(FresnelPair::new(integral.cos, sign * integral.sin))
                .scale(1. / root)
        }
    };
    let i0 = if b.abs().max(d1.abs()) < cutoff {
        let delta = canonical_primitive(u1).sub(canonical_primitive(u0));
        station
            .mul(FresnelPair::new(delta.cos, sign * delta.sin))
            .scale(root.recip())
    } else {
        primitive(u1, d1, 1.0, e1).sub(primitive(u0, b, 0.0, e0))
    };

    let mut values = [FresnelPair::default(); N];
    values[0] = i0;
    if N == 3 {
        // Integration by parts, stable here because |b/q| is bounded.
        let i1 = e1.sub(e0).minus_i().sub(i0.scale(b)).scale(0.5 / q);
        let i2 = e1.sub(i0).minus_i().sub(i1.scale(b)).scale(0.5 / q);
        values[1] = i1;
        values[2] = i2;
    }
    values
}
