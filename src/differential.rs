//! Analytic planar differential geometry and curve diagnostics.
//!
//! The formulas correspond to the public differential-geometric methods
//! of Bertolazzi and Frego's original Clothoids library (BSD-2-Clause).

use crate::{Clothoid, CompositeCurve, CurveSample, Error, Point, geometry::reduced_heading};

/// Analytic derivatives with respect to base arc length.
/// Array entries are ordered from first to fourth (position) or
/// first to third (heading).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveDerivatives {
    pub sample: CurveSample,
    pub position_derivatives: [Point; 4],
    pub heading_derivatives: [f64; 3],
}

impl CurveDerivatives {
    /// Derivatives of the unit tangent, first through third order.
    pub fn tangent_derivatives(&self) -> [Point; 3] {
        [
            self.position_derivatives[1],
            self.position_derivatives[2],
            self.position_derivatives[3],
        ]
    }
    /// Derivatives of the left unit normal, first through third order.
    pub fn normal_derivatives(&self) -> [Point; 3] {
        self.tangent_derivatives().map(|p| Point::new(-p.y, p.x))
    }
}

/// ISO parallel position and its first three derivatives with respect
/// to the *base* arc length, including at a cusp or collapsed arc.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OffsetDerivatives {
    pub position: Point,
    pub derivatives: [Point; 3],
}

fn linear(a: f64, t: Point, b: f64, n: Point) -> Point {
    Point::new(a.mul_add(t.x, b * n.x), a.mul_add(t.y, b * n.y))
}

fn finite(value: f64) -> Result<f64, Error> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::NumericalRange)
    }
}

impl Clothoid {
    pub fn derivatives_at(&self, s: f64) -> Result<CurveDerivatives, Error> {
        let sample = self.sample(s)?;
        let (sin, cos) = reduced_heading(self, s)?.sin_cos();
        let t = Point::new(cos, sin);
        let n = Point::new(-sin, cos);
        let k = sample.curvature;
        let dk = self.curvature_rate();
        let k2 = k * k;
        let derivatives = [
            t,
            linear(0., t, k, n),
            linear(-k2, t, dk, n),
            linear(-3. * k * dk, t, -k2 * k, n),
        ];
        if derivatives.iter().any(|p| !p.is_finite()) {
            return Err(Error::NumericalRange);
        }
        Ok(CurveDerivatives {
            sample,
            position_derivatives: derivatives,
            heading_derivatives: [k, dk, 0.],
        })
    }

    /// Evaluate the offset and its derivatives in the ISO convention.
    /// Unlike offset arc-length derivatives, these remain defined even
    /// when the signed speed 1 - d*kappa is zero.
    pub fn offset_derivatives_at(&self, s: f64, distance: f64) -> Result<OffsetDerivatives, Error> {
        if !distance.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let state = self.sample(s)?;
        let (sin, cos) = reduced_heading(self, s)?.sin_cos();
        let t = Point::new(cos, sin);
        let n = Point::new(-sin, cos);
        let k = state.curvature;
        let dk = self.curvature_rate();
        let q = (-distance).mul_add(k, 1.);
        let dq = -distance * dk;
        let derivatives = [
            linear(q, t, 0., n),
            linear(dq, t, q * k, n),
            linear(-(q * k) * k, t, q * dk + 2. * dq * k, n),
        ];
        if derivatives.iter().any(|p| !p.is_finite()) {
            return Err(Error::NumericalRange);
        }
        let position = Point::new(
            distance.mul_add(n.x, state.pose.position.x),
            distance.mul_add(n.y, state.pose.position.y),
        );
        if !position.is_finite() {
            return Err(Error::NumericalRange);
        }
        Ok(OffsetDerivatives {
            position,
            derivatives,
        })
    }

    /// Minimum and maximum signed curvature.
    pub fn curvature_range(&self) -> Result<[f64; 2], Error> {
        let a = self.initial_curvature();
        let b = self.curvature_at(self.length())?;
        Ok([a.min(b), a.max(b)])
    }

    /// Extremes of the unwrapped heading change relative to the start
    /// (matching upstream theta_min_max's relative-angle convention).
    pub fn heading_change_range(&self) -> Result<[f64; 2], Error> {
        let a = self.initial_curvature();
        let b = self.curvature_at(self.length())?;
        let total = finite((0.5 * a + 0.5 * b) * self.length())?;
        let mut lo = total.min(0.);
        let mut hi = total.max(0.);
        if a != 0. && b != 0. && a.signum() != b.signum() {
            let inflection = (-a / self.curvature_rate()).clamp(0., self.length());
            let turn = finite((0.5 * a) * inflection)?;
            lo = lo.min(turn);
            hi = hi.max(turn);
        }
        Ok([lo, hi])
    }

    /// Integrated absolute curvature (total angular variation).
    pub fn heading_total_variation(&self) -> Result<f64, Error> {
        let a = self.initial_curvature();
        let b = self.curvature_at(self.length())?;
        if a != 0. && b != 0. && a.signum() != b.signum() {
            let split = (-a / self.curvature_rate()).clamp(0., self.length());
            finite((0.5 * a.abs()) * split + (0.5 * b.abs()) * (self.length() - split))
        } else {
            finite((0.5 * a.abs() + 0.5 * b.abs()) * self.length())
        }
    }

    pub fn curvature_total_variation(&self) -> Result<f64, Error> {
        finite(self.curvature_rate().abs() * self.length())
    }

    fn midpoint_curvature(&self) -> Result<(f64, f64), Error> {
        let a = self.initial_curvature();
        let b = self.curvature_at(self.length())?;
        Ok((0.5 * a + 0.5 * b, 0.5 * b - 0.5 * a))
    }

    /// Integral of squared curvature, equivalently squared acceleration
    /// of the unit-speed planar position.
    pub fn integral_curvature2(&self) -> Result<f64, Error> {
        if self.length() == 0. {
            return Ok(0.);
        }
        let (m, d) = self.midpoint_curvature()?;
        finite(self.length() * (m * m + d * d / 3.))
    }

    /// Integral of squared unit-speed jerk, kappa^4 + kappa_rate^2.
    pub fn integral_jerk2(&self) -> Result<f64, Error> {
        if self.length() == 0. {
            return Ok(0.);
        }
        let (m, d) = self.midpoint_curvature()?;
        let (m2, d2) = (m * m, d * d);
        let dk = self.curvature_rate();
        finite(self.length() * (m2 * m2 + 2. * m2 * d2 + d2 * d2 / 5. + dk * dk))
    }

    /// Integral of squared fourth position derivative (snap):
    /// kappa^6 + 9*kappa^2*kappa_rate^2 for a clothoid.
    pub fn integral_snap2(&self) -> Result<f64, Error> {
        if self.length() == 0. {
            return Ok(0.);
        }
        let (m, d) = self.midpoint_curvature()?;
        let (m2, d2) = (m * m, d * d);
        let dk = self.curvature_rate();
        let mean2 = m2 + d2 / 3.;
        let mean6 = m2 * m2 * m2 + 5. * m2 * m2 * d2 + 3. * m2 * d2 * d2 + d2 * d2 * d2 / 7.;
        finite(self.length() * (mean6 + 9. * dk * dk * mean2))
    }
}

impl CompositeCurve {
    /// One-sided segment derivatives at an interior knot follow the
    /// shared sample convention (the preceding segment).
    pub fn derivatives_at(&self, s: f64) -> Result<CurveDerivatives, Error> {
        let (i, local) = self.locate(s)?;
        self.segments()[i].derivatives_at(local)
    }
    pub fn offset_derivatives_at(&self, s: f64, distance: f64) -> Result<OffsetDerivatives, Error> {
        let (i, local) = self.locate(s)?;
        self.segments()[i].offset_derivatives_at(local, distance)
    }
}
