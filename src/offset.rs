//! Regular and piecewise parallel curves, with positive offset to the left of traversal.
//! This corresponds to the ISO normal convention of upstream Clothoids.

use crate::{
    ArcLengthCurve, BoundingBox, Clothoid, CompositeCurve, CurveSample, Error, Point, Pose,
    fit::relative_angle,
    geometry::{bounds_with, linear_speed_inverse, phase_rounding_margin, reduced_heading},
    query::QueryArc,
};

/// A regular parallel of a clothoid, parameterized by its own arc length.
///
/// Offsets are generally not clothoids. Direct construction rejects
/// vanishing speed. A piecewise offset can contain branches with a
/// singular endpoint, or a collapsed circular branch of zero length.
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

    /// Construct an offset permitting cusps and collapsed circular arcs.
    /// The result is split into constant-orientation branches.
    pub fn offset_with_cusps(&self, distance: f64) -> Result<CompositeOffsetCurve, Error> {
        CompositeOffsetCurve::with_cusps(&[*self], &[self.length()], distance)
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

const SPEED_ZERO: f64 = 16. * f64::EPSILON;

fn endpoint_speeds(base: &Clothoid, distance: f64) -> Result<(f64, f64), Error> {
    if !distance.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    let q0 = (-distance).mul_add(base.initial_curvature(), 1.);
    let q1 = (-distance).mul_add(base.curvature_at(base.length())?, 1.);
    if !q0.is_finite() || !q1.is_finite() {
        return Err(Error::NumericalRange);
    }
    Ok((q0, q1))
}

impl OffsetCurve {
    pub fn new(base: Clothoid, distance: f64) -> Result<Self, Error> {
        let (q0, q1) = endpoint_speeds(&base, distance)?;
        if q0.abs() <= SPEED_ZERO || q1.abs() <= SPEED_ZERO || q0.signum() != q1.signum() {
            return Err(Error::SingularOffset);
        }
        Self::branch(base, distance, q0, q1)
    }

    // A branch has no internal reversal. Zero endpoint speeds are
    // retained exactly, even when trimming introduces rounding in kappa.
    fn branch(base: Clothoid, distance: f64, q0: f64, q1: f64) -> Result<Self, Error> {
        let length = (0.5 * q0.abs() + 0.5 * q1.abs()) * base.length();
        if !length.is_finite() || (base.length() > 0.0 && length == 0.0 && (q0 != 0. || q1 != 0.)) {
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

    fn collapsed(&self) -> bool {
        self.q0 == 0. && self.q1 == 0.
    }

    fn orientation(&self) -> f64 {
        if self.q0 != 0. {
            self.q0.signum()
        } else if self.q1 != 0. {
            self.q1.signum()
        } else {
            1.
        }
    }

    fn speed_at_base(&self, s: f64, k: f64) -> f64 {
        if self.q0 != 0. && self.q1 != 0. {
            (-self.distance).mul_add(k, 1.)
        } else if self.base.length() == 0. || self.collapsed() {
            0.
        } else {
            // Avoid subtractive cancellation as the speed goes to zero.
            self.q0 * ((self.base.length() - s) / self.base.length())
                + self.q1 * (s / self.base.length())
        }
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

    /// Map a base clothoid arc length to this parallel branch's arc length.
    pub fn offset_parameter(&self, base_s: f64) -> Result<f64, Error> {
        let k = self.base.curvature_at(base_s)?;
        if base_s == 0. {
            return Ok(0.);
        }
        if base_s == self.base.length() {
            return Ok(self.length);
        }
        let q = self.speed_at_base(base_s, k);
        let s = (0.5 * self.q0.abs() + 0.5 * q.abs()) * base_s;
        if !s.is_finite() {
            return Err(Error::NumericalRange);
        }
        Ok(s.min(self.length))
    }

    // Only lines, circles and zero-offset curves are themselves clothoids.
    pub(crate) fn equivalent_clothoid(&self) -> Result<Option<Clothoid>, Error> {
        if self.collapsed() {
            return Ok(Some(Clothoid::segment(
                Pose {
                    position: self.position_at(0.)?,
                    heading: self.base.start().heading,
                },
                0.,
            )?));
        }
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
        let q = self.speed_at_base(base_s, state.curvature);
        if q == 0.0 {
            return Err(Error::SingularOffset);
        }
        let curvature = state.curvature / q.abs();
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
        if self.collapsed() {
            let p = self.position_at(0.)?;
            return Ok(BoundingBox::between(p, p));
        }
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
        let base_s = self.base_parameter(s)?;
        let k = self.base.curvature_at(base_s)?;
        let speed = self.speed_at_base(base_s, k).abs();
        if speed == 0. {
            return Err(Error::SingularOffset);
        }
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
        Ok(if self.orientation() > 0. {
            heading
        } else {
            heading + std::f64::consts::PI
        })
    }
    fn query_curvature(&self, s: f64) -> Result<f64, Error> {
        // Only query algorithms may use an infinite limiting curvature.
        // Public samples at singular parameters still return an error.
        match self.curvature_at(s) {
            Err(Error::SingularOffset) if !self.collapsed() => {
                Ok(f64::INFINITY.copysign(self.base.curvature_at(self.base_parameter(s)?)?))
            }
            other => other,
        }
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

/// A piecewise parallel, parameterized by its own arc length.
/// Regular construction rejects cusps and tangent discontinuities;
/// opt-in construction splits at cusps and retains zero-length
/// collapsed arcs. Disconnected offset corners are not bridged.
#[derive(Debug, Clone, PartialEq)]
pub struct CompositeOffsetCurve {
    segments: Vec<OffsetCurve>,
    ends: Vec<f64>,
    base_ends: Vec<f64>,
    singular: Vec<f64>,
}

impl CompositeCurve {
    pub fn offset_position_at(&self, s: f64, distance: f64) -> Result<Point, Error> {
        let (i, local) = self.locate(s)?;
        self.segments()[i].offset_position_at(local, distance)
    }

    pub fn offset(&self, distance: f64) -> Result<CompositeOffsetCurve, Error> {
        CompositeOffsetCurve::new(self, distance)
    }

    /// Construct a continuous piecewise offset including singular
    /// branch endpoints. Disconnected offset corners return an error.
    pub fn offset_with_cusps(&self, distance: f64) -> Result<CompositeOffsetCurve, Error> {
        CompositeOffsetCurve::with_cusps(self.segments(), self.segment_ends(), distance)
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
            singular: Vec::new(),
        })
    }

    fn with_cusps(base: &[Clothoid], base_ends: &[f64], distance: f64) -> Result<Self, Error> {
        if !distance.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let mut segments: Vec<OffsetCurve> = Vec::new();
        let mut branch_base_ends = Vec::new();
        let mut ends = Vec::new();
        let mut singular = Vec::new();
        let mut total = 0.;
        let mut base_begin = 0.;
        let zero = |q: f64| if q.abs() <= SPEED_ZERO { 0. } else { q };
        for (i, &curve) in base.iter().enumerate() {
            let (q0, q1) = endpoint_speeds(&curve, distance)?;
            let (q0, q1) = (zero(q0), zero(q1));
            let mut branches = Vec::with_capacity(2);
            if q0 != 0. && q1 != 0. && q0.signum() != q1.signum() {
                let scale = q0.abs().max(q1.abs());
                let a = q0.abs() / scale;
                let b = q1.abs() / scale;
                let cut = curve.length() * (a / (a + b));
                let global_cut = base_begin + cut;
                if cut <= 0.
                    || cut >= curve.length()
                    || global_cut <= base_begin
                    || global_cut >= base_ends[i]
                {
                    return Err(Error::NumericalRange);
                }
                let (left, right) = curve.split_at(cut)?;
                branches.push((OffsetCurve::branch(left, distance, q0, 0.)?, global_cut));
                branches.push((OffsetCurve::branch(right, distance, 0., q1)?, base_ends[i]));
            } else {
                branches.push((OffsetCurve::branch(curve, distance, q0, q1)?, base_ends[i]));
            }
            for (branch, base_end) in branches {
                if let Some(previous) = segments.last() {
                    let p = previous.position_at(previous.length())?;
                    let q = branch.position_at(0.)?;
                    let scale = previous
                        .base
                        .length()
                        .max(branch.base.length())
                        .max(distance.abs());
                    let gap = (p.x - q.x).hypot(p.y - q.y);
                    if gap > 1e-10 * scale {
                        return Err(Error::DiscontinuousJoin { index: i });
                    }
                    let turn = relative_angle(
                        previous.query_heading(previous.length())?,
                        branch.query_heading(0.)?,
                    )
                    .abs();
                    if turn > 1e-10 {
                        singular.push(total);
                    }
                }
                if branch.q0 == 0. {
                    singular.push(total);
                }
                let next = total + branch.length();
                if !next.is_finite() || (branch.length() > 0. && next <= total) {
                    return Err(Error::NumericalRange);
                }
                total = next;
                if branch.q1 == 0. {
                    singular.push(total);
                }
                ends.push(total);
                branch_base_ends.push(base_end);
                segments.push(branch);
            }
            base_begin = base_ends[i];
        }
        singular.dedup();
        Ok(Self {
            segments,
            ends,
            base_ends: branch_base_ends,
            singular,
        })
    }

    /// Arc lengths at cusps, collapsed arcs and nondifferentiable joins.
    /// Position evaluation and geometric queries remain available;
    /// sampling tangent and curvature there returns `SingularOffset`.
    pub fn singular_parameters(&self) -> &[f64] {
        &self.singular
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
    /// If a circular interval has collapsed, choose its earliest base
    /// parameter among the multiple preimages.
    pub fn base_parameter(&self, s: f64) -> Result<f64, Error> {
        let (i, local) = self.locate(s)?;
        let begin = if i == 0 { 0. } else { self.base_ends[i - 1] };
        if self.segments[i].length() == 0. {
            return Ok(begin);
        }
        if local == self.segments[i].length() {
            return Ok(self.base_ends[i]);
        }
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
        if self.singular.binary_search_by(|p| p.total_cmp(&s)).is_ok() {
            return Err(Error::SingularOffset);
        }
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
