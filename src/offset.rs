//! Regular parallel curves, with positive offset to the left of traversal.
//! This corresponds to the ISO normal convention of upstream Clothoids.

use crate::{
    ArcLengthCurve, BoundingBox, Clothoid, CompositeCurve, CurveSample, Error, Point, Pose,
    fit::relative_angle,
    geometry::{bounds_with, linear_speed_inverse, phase_rounding_margin, reduced_heading},
    query::QueryArc,
};

/// A regular parallel of a clothoid, parameterized by its own arc length.
///
/// Offsets are generally not clothoids. If the factor 1-d*kappa vanishes
/// anywhere on the base curve, construction returns `SingularOffset`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OffsetCurve {
    base: Clothoid,
    distance: f64,
    q0: f64,
    q1: f64,
    length: f64,
}

impl Clothoid {
    /// Evaluate the parallel position at the base curve's arc length.
    ///
    /// Positive distance is to the left. Unlike [Self::offset], this
    /// point evaluator also permits cusp and collapsed offsets.
    pub fn offset_position_at(&self, s: f64, distance: f64) -> Result<Point, Error> {
        if !distance.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let position = self.position_at(s)?;
        let (sin, cos) = reduced_heading(self, s)?.sin_cos();
        offset_point(position, sin, cos, distance)
    }

    /// Construct a regular parallel curve.
    pub fn offset(&self, distance: f64) -> Result<OffsetCurve, Error> {
        OffsetCurve::new(*self, distance)
    }
}

fn offset_point(p: Point, sin: f64, cos: f64, d: f64) -> Result<Point, Error> {
    let result = Point::new((-sin).mul_add(d, p.x), cos.mul_add(d, p.y));
    if result.is_finite() {
        Ok(result)
    } else {
        Err(Error::NumericalRange)
    }
}

impl OffsetCurve {
    pub fn new(base: Clothoid, distance: f64) -> Result<Self, Error> {
        if !distance.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let q0 = (-distance).mul_add(base.initial_curvature(), 1.0);
        let q1 = (-distance).mul_add(base.curvature_at(base.length())?, 1.0);
        if !q0.is_finite() || !q1.is_finite() {
            return Err(Error::NumericalRange);
        }
        if q0.abs() <= 16.0 * f64::EPSILON
            || q1.abs() <= 16.0 * f64::EPSILON
            || q0.signum() != q1.signum()
        {
            return Err(Error::SingularOffset);
        }
        let length = (0.5 * q0.abs() + 0.5 * q1.abs()) * base.length();
        if !length.is_finite() || (base.length() > 0.0 && length == 0.0) {
            return Err(Error::NumericalRange);
        }
        // Check endpoint positions are representable.
        base.offset_position_at(0.0, distance)?;
        base.offset_position_at(base.length(), distance)?;
        Ok(Self {
            base,
            distance,
            q0,
            q1,
            length,
        })
    }

    pub fn base(&self) -> &Clothoid {
        &self.base
    }
    pub fn distance(&self) -> f64 {
        self.distance
    }
    pub fn length(&self) -> f64 {
        self.length
    }

    /// Map the parallel's arc length to the base clothoid's arc length.
    pub fn base_parameter(&self, s: f64) -> Result<f64, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0.0 || s > self.length {
            return Err(Error::ParameterOutOfRange);
        }
        if s == 0.0 {
            return Ok(0.0);
        }
        if s == self.length {
            return Ok(self.base.length());
        }
        let t = linear_speed_inverse(self.q0.abs(), self.q1.abs(), s / self.length);
        Ok(self.base.length() * t)
    }

    /// Map a base clothoid arc length to this regular parallel's arc length.
    pub fn offset_parameter(&self, base_s: f64) -> Result<f64, Error> {
        let k = self.base.curvature_at(base_s)?;
        if base_s == 0. {
            return Ok(0.);
        }
        if base_s == self.base.length() {
            return Ok(self.length);
        }
        let q = (-self.distance).mul_add(k, 1.);
        let s = (0.5 * self.q0.abs() + 0.5 * q.abs()) * base_s;
        if !s.is_finite() {
            return Err(Error::NumericalRange);
        }
        Ok(s.min(self.length))
    }

    // Only lines, circles and zero-offset curves are themselves clothoids.
    pub(crate) fn equivalent_clothoid(&self) -> Result<Option<Clothoid>, Error> {
        if self.distance == 0. {
            return Ok(Some(self.base));
        }
        if self.base.curvature_rate() != 0. {
            return Ok(None);
        }
        let start = self.sample(0.)?;
        Ok(Some(Clothoid::new(
            start.pose,
            start.curvature,
            0.,
            self.length,
        )?))
    }

    pub fn position_at(&self, s: f64) -> Result<Point, Error> {
        self.base
            .offset_position_at(self.base_parameter(s)?, self.distance)
    }

    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        let base_s = self.base_parameter(s)?;
        let state = self.base.sample(base_s)?;
        let q = (-self.distance).mul_add(state.curvature, 1.0);
        let curvature = state.curvature / q.abs();
        if q == 0.0 {
            return Err(Error::SingularOffset);
        }
        if !curvature.is_finite() {
            return Err(Error::NumericalRange);
        }
        let heading = if q > 0.0 {
            state.pose.heading
        } else {
            let (sin, cos) = reduced_heading(&self.base, base_s)?.sin_cos();
            (-sin).atan2(-cos)
        };
        Ok(CurveSample {
            pose: Pose {
                position: self.base.offset_position_at(base_s, self.distance)?,
                heading,
            },
            curvature,
        })
    }

    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        bounds_with(
            &self.base,
            |s| self.base.offset_position_at(s, self.distance),
            self.base.length().max(self.length).max(self.distance.abs()),
        )
    }
}

impl ArcLengthCurve for OffsetCurve {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
    fn position_at(&self, s: f64) -> Result<Point, Error> {
        self.position_at(s)
    }
    fn curvature_at(&self, s: f64) -> Result<f64, Error> {
        let k = self.base.curvature_at(self.base_parameter(s)?)?;
        let speed = (-self.distance).mul_add(k, 1.).abs();
        let curv = k / speed;
        if curv.is_finite() {
            Ok(curv)
        } else {
            Err(Error::NumericalRange)
        }
    }
}

impl QueryArc for OffsetCurve {
    fn query_heading(&self, s: f64) -> Result<f64, Error> {
        let heading = reduced_heading(&self.base, self.base_parameter(s)?)?;
        Ok(if self.q0 > 0. {
            heading
        } else {
            heading + std::f64::consts::PI
        })
    }
    fn query_margin(&self) -> f64 {
        phase_rounding_margin(&self.base) + 64. * f64::EPSILON * self.distance.abs()
    }
    fn base_geometry(&self) -> &Clothoid {
        &self.base
    }
    fn parameter_at_base(&self, s: f64) -> Result<f64, Error> {
        self.offset_parameter(s)
    }
}

/// A regular parallel of a G¹/G² clothoid list, parameterized by its own
/// arc length. G0 corners and orientation flips at joins are rejected.
#[derive(Debug, Clone, PartialEq)]
pub struct CompositeOffsetCurve {
    segments: Vec<OffsetCurve>,
    ends: Vec<f64>,
    base_ends: Vec<f64>,
}

impl CompositeCurve {
    pub fn offset_position_at(&self, s: f64, distance: f64) -> Result<Point, Error> {
        let (i, local) = self.locate(s)?;
        self.segments()[i].offset_position_at(local, distance)
    }

    pub fn offset(&self, distance: f64) -> Result<CompositeOffsetCurve, Error> {
        CompositeOffsetCurve::new(self, distance)
    }
}

impl CompositeOffsetCurve {
    pub fn new(base: &CompositeCurve, distance: f64) -> Result<Self, Error> {
        if !distance.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let segments = base
            .segments()
            .iter()
            .map(|c| c.offset(distance))
            .collect::<Result<Vec<_>, _>>()?;
        let mut ends = Vec::with_capacity(segments.len());
        let mut total = 0.0;
        for (i, segment) in segments.iter().enumerate() {
            if i > 0 {
                let previous = &segments[i - 1];
                let left = previous.sample(previous.length())?;
                let right = segment.sample(0.)?;
                let scale = previous.length().max(segment.length());
                let error = ((left.pose.position.x - right.pose.position.x) / scale)
                    .hypot((left.pose.position.y - right.pose.position.y) / scale);
                if previous.q1.signum() != segment.q0.signum()
                    || error > 1e-10
                    || relative_angle(left.pose.heading, right.pose.heading).abs() > 1e-10
                {
                    return Err(Error::DiscontinuousJoin { index: i });
                }
            }
            let next = total + segment.length();
            if !next.is_finite() || next <= total {
                return Err(Error::NumericalRange);
            }
            total = next;
            ends.push(total);
        }
        Ok(Self {
            segments,
            ends,
            base_ends: base.segment_ends().to_vec(),
        })
    }

    pub fn segments(&self) -> &[OffsetCurve] {
        &self.segments
    }
    pub fn segment_ends(&self) -> &[f64] {
        &self.ends
    }
    pub fn length(&self) -> f64 {
        self.ends[self.ends.len() - 1]
    }

    fn locate(&self, s: f64) -> Result<(usize, f64), Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0.0 || s > self.length() {
            return Err(Error::ParameterOutOfRange);
        }
        let i = self.ends.partition_point(|&end| end < s);
        let begin = if i == 0 { 0.0 } else { self.ends[i - 1] };
        let local = if s == self.ends[i] {
            self.segments[i].length()
        } else {
            (s - begin).min(self.segments[i].length())
        };
        Ok((i, local))
    }

    /// Convert global offset arc length to global base arc length.
    pub fn base_parameter(&self, s: f64) -> Result<f64, Error> {
        let (i, local) = self.locate(s)?;
        if local == self.segments[i].length() {
            return Ok(self.base_ends[i]);
        }
        let begin = if i == 0 { 0. } else { self.base_ends[i - 1] };
        Ok(begin + self.segments[i].base_parameter(local)?)
    }

    /// Convert global base arc length to global offset arc length.
    pub fn offset_parameter(&self, s: f64) -> Result<f64, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let base_length = self.base_ends[self.base_ends.len() - 1];
        if s < 0. || s > base_length {
            return Err(Error::ParameterOutOfRange);
        }
        let i = self.base_ends.partition_point(|&end| end < s);
        if s == self.base_ends[i] {
            return Ok(self.ends[i]);
        }
        let begin = if i == 0 { 0. } else { self.base_ends[i - 1] };
        let local = (s - begin).min(self.segments[i].base().length());
        Ok(self.global_parameter(i, self.segments[i].offset_parameter(local)?))
    }

    pub(crate) fn global_parameter(&self, index: usize, local: f64) -> f64 {
        if local == self.segments[index].length() {
            self.ends[index]
        } else {
            let begin = if index == 0 { 0. } else { self.ends[index - 1] };
            begin + local
        }
    }

    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        let (i, local) = self.locate(s)?;
        self.segments[i].sample(local)
    }

    pub fn position_at(&self, s: f64) -> Result<Point, Error> {
        let (i, local) = self.locate(s)?;
        self.segments[i].position_at(local)
    }

    pub fn bounding_box(&self) -> Result<BoundingBox, Error> {
        let mut bounds = self.segments[0].bounding_box()?;
        for segment in &self.segments[1..] {
            bounds = bounds.union(&segment.bounding_box()?);
        }
        Ok(bounds)
    }
}

impl ArcLengthCurve for CompositeOffsetCurve {
    fn length(&self) -> f64 {
        self.length()
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        self.sample(s)
    }
    fn position_at(&self, s: f64) -> Result<Point, Error> {
        self.position_at(s)
    }
}
