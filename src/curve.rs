use crate::{Error, fresnel};

/// A point in the plane.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    pub(crate) fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }
}

/// A position and tangent heading (in radians).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Pose {
    pub position: Point,
    pub heading: f64,
}

impl Pose {
    pub const fn new(x: f64, y: f64, heading: f64) -> Self {
        Self {
            position: Point::new(x, y),
            heading,
        }
    }

    pub(crate) fn is_finite(self) -> bool {
        self.position.is_finite() && self.heading.is_finite()
    }
}

/// Position, tangent heading and signed curvature at an arc length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveSample {
    pub pose: Pose,
    pub curvature: f64,
}

impl CurveSample {
    /// Unit tangent vector.
    pub fn tangent(self) -> Point {
        let (sin, cos) = self.pose.heading.sin_cos();
        Point::new(cos, sin)
    }

    /// Left-facing unit normal vector.
    pub fn normal(self) -> Point {
        let (sin, cos) = self.pose.heading.sin_cos();
        Point::new(-sin, cos)
    }
}

/// An arc-length-parameterized planar clothoid.
///
/// Heading and curvature at distance `s` are given by
/// `theta(s) = theta0 + k0*s + dk*s²/2` and `k(s) = k0 + dk*s`.
/// A straight segment and a circular arc are special cases.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Clothoid {
    start: Pose,
    k0: f64,
    dk: f64,
    length: f64,
}

impl Clothoid {
    /// Construct a clothoid from its initial pose, signed curvature,
    /// curvature derivative with respect to arc length, and nonnegative length.
    pub fn new(start: Pose, k0: f64, dk: f64, length: f64) -> Result<Self, Error> {
        if !start.is_finite() || !k0.is_finite() || !dk.is_finite() || !length.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if length < 0.0 {
            return Err(Error::NegativeLength);
        }
        Ok(Self {
            start,
            k0,
            dk,
            length,
        })
    }

    /// Construct a straight segment.
    pub fn segment(start: Pose, length: f64) -> Result<Self, Error> {
        Self::new(start, 0.0, 0.0, length)
    }

    /// Construct a circular arc of constant signed curvature.
    pub fn circle_arc(start: Pose, curvature: f64, length: f64) -> Result<Self, Error> {
        Self::new(start, curvature, 0.0, length)
    }

    /// Fit a single clothoid to two endpoint positions and tangent headings
    /// (G¹ Hermite interpolation).
    ///
    /// Headings are matched modulo 2π. The usual branch uses principal
    /// chord-relative angles; near the backwards-angle seam the adjacent
    /// branch is also considered. The solver may fail on difficult
    /// configurations and does not guarantee a globally shortest clothoid.
    pub fn fit_g1(start: Pose, end: Pose) -> Result<Self, Error> {
        crate::fit::fit_g1(start, end)
    }

    pub fn start(&self) -> Pose {
        self.start
    }

    pub fn initial_curvature(&self) -> f64 {
        self.k0
    }

    /// Rate of change of curvature with respect to arc length.
    pub fn curvature_rate(&self) -> f64 {
        self.dk
    }

    pub fn length(&self) -> f64 {
        self.length
    }

    fn check_parameter(&self, s: f64) -> Result<(), Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0.0 || s > self.length {
            return Err(Error::ParameterOutOfRange);
        }
        Ok(())
    }

    /// Signed curvature at an arc length in `[0, length]`.
    pub fn curvature_at(&self, s: f64) -> Result<f64, Error> {
        self.check_parameter(s)?;
        finite(self.dk.mul_add(s, self.k0))
    }

    /// Unwrapped tangent heading at an arc length in `[0, length]`.
    pub fn heading_at(&self, s: f64) -> Result<f64, Error> {
        self.check_parameter(s)?;
        let mean_curvature = if needs_rescaled_half_rate(self.dk, s) {
            0.5 * (self.dk * s) + self.k0
        } else {
            (0.5 * self.dk).mul_add(s, self.k0)
        };
        finite(mean_curvature.mul_add(s, self.start.heading))
    }

    /// Evaluate a point at an arc length in `[0, length]`.
    ///
    /// Lines and circular arcs use closed forms. General clothoids use
    /// generalized Fresnel integrals with bounded computational cost.
    pub fn position_at(&self, s: f64) -> Result<Point, Error> {
        self.check_parameter(s)?;
        if s == 0.0 {
            return Ok(self.start.position);
        }

        let b = finite(self.k0 * s)?;
        let (x, y) = if self.dk == 0.0 {
            let half = 0.5 * b;
            let (sin, cos) = half.sin_cos();
            let sinc = if half.abs() < 1e-4 {
                let z = half * half;
                1.0 - z / 6.0 + z * z / 120.0
            } else {
                sin / half
            };
            (sinc * cos, sinc * sin)
        } else {
            let a = finite(half_rate_product(self.dk, s) * s)?;
            let integral = fresnel::integrate::<1>(a, b, 0.0)?[0];
            (integral.cos, integral.sin)
        };

        let (sin, cos) = self.start.heading.sin_cos();
        Ok(Point::new(
            finite((cos * x - sin * y).mul_add(s, self.start.position.x))?,
            finite((sin * x + cos * y).mul_add(s, self.start.position.y))?,
        ))
    }

    /// Evaluate position, heading and curvature at an arc length.
    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        Ok(CurveSample {
            pose: Pose {
                position: self.position_at(s)?,
                heading: self.heading_at(s)?,
            },
            curvature: self.curvature_at(s)?,
        })
    }

    /// Evaluate the end of the curve.
    pub fn end(&self) -> Result<CurveSample, Error> {
        self.sample(self.length)
    }

    /// Reverse traversal, preserving the geometric locus and length.
    pub fn reversed(&self) -> Result<Self, Error> {
        let end = self.end()?;
        let (sin, cos) = crate::geometry::reduced_heading(self, self.length)?.sin_cos();
        Self::new(
            Pose {
                position: end.pose.position,
                heading: (-sin).atan2(-cos),
            },
            -end.curvature,
            self.dk,
            self.length,
        )
    }
}

// Halving a subnormal rate before multiplying by a large parameter
// can erase a perfectly representable quadratic phase.
pub(crate) fn needs_rescaled_half_rate(rate: f64, s: f64) -> bool {
    rate != 0.0 && rate.abs() < 2. * f64::MIN_POSITIVE && s >= 1.
}

pub(crate) fn half_rate_product(rate: f64, s: f64) -> f64 {
    if needs_rescaled_half_rate(rate, s) {
        0.5 * (rate * s)
    } else {
        (0.5 * rate) * s
    }
}

fn finite(value: f64) -> Result<f64, Error> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::NumericalRange)
    }
}
