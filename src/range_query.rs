//! Restricted list queries, retaining the original global parameters.

use crate::{
    Clothoid, CompositeCurve, Continuity, Error, Point, Projection,
    geometry::validate_interval,
    query::{diff, dot},
};

/// Closest point on a selected segment of a composite curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SegmentProjection {
    pub segment_index: usize,
    /// The arc length is global, not relative to the selected range.
    pub projection: Projection,
}

impl Clothoid {
    /// Project onto a closed arc-length interval, returning the original parameter.
    /// A zero-length interval is a point query.
    pub fn project_in_range(
        &self,
        point: Point,
        start: f64,
        end: f64,
    ) -> Result<Projection, Error> {
        validate_interval(self.length(), start, end)?;
        let mut p = self.trimmed(start, end)?.project(point)?;
        p.s = if p.s == end - start {
            end
        } else {
            (start + p.s).min(end)
        };
        Ok(p)
    }
}

impl CompositeCurve {
    /// Project onto an inclusive range of segment indices. Descending indices
    /// traverse the seam only for a geometrically closed curve.
    pub fn project_in_segments(
        &self,
        point: Point,
        first: usize,
        last: usize,
    ) -> Result<SegmentProjection, Error> {
        self.check_segment_range(first, last)?;
        let mut best = None;
        let mut i = first;
        loop {
            let mut p = self.segments()[i].project(point)?;
            p.s = self.global_parameter(i, p.s);
            update(
                &mut best,
                SegmentProjection {
                    segment_index: i,
                    projection: p,
                },
            );
            if i == last {
                break;
            }
            i = (i + 1) % self.segments().len();
        }
        best.ok_or(Error::EmptyCurve)
    }

    /// Project onto a global arc-length interval, including both boundaries.
    /// Descending endpoints select the tail and head of a closed curve.
    /// Endpoints must be in [0, length()]; equal endpoints select one point.
    pub fn project_in_range(
        &self,
        point: Point,
        start: f64,
        end: f64,
    ) -> Result<SegmentProjection, Error> {
        self.locate(start)?;
        self.locate(end)?;
        if start > end {
            if !self.is_closed(Continuity::G0)? {
                return Err(Error::ParameterOutOfRange);
            }
            let mut best = Some(self.project_in_range(point, start, self.length())?);
            update(&mut best, self.project_in_range(point, 0., end)?);
            return best.ok_or(Error::EmptyCurve);
        }
        let (first, a) = self.locate(start)?;
        let (last, b) = self.locate(end)?;
        let mut best = None;
        for i in first..=last {
            let c = &self.segments()[i];
            let lo = if i == first { a } else { 0. };
            let hi = if i == last { b } else { c.length() };
            let mut p = c.project_in_range(point, lo, hi)?;
            p.s = self.global_parameter(i, p.s).clamp(start, end);
            update(
                &mut best,
                SegmentProjection {
                    segment_index: i,
                    projection: p,
                },
            );
        }
        best.ok_or(Error::EmptyCurve)
    }

    /// Find a nearest orthogonal segment projection (upstream findST1).
    /// A nonorthogonal endpoint minimum is not a valid normal coordinate.
    /// Returns None if no selected segment has an orthogonal closest point.
    pub fn find_st_in_segments(
        &self,
        point: Point,
        first: usize,
        last: usize,
    ) -> Result<Option<SegmentProjection>, Error> {
        self.check_segment_range(first, last)?;
        let mut best = None;
        let mut i = first;
        loop {
            let c = &self.segments()[i];
            let mut p = c.project(point)?;
            let theta = crate::geometry::reduced_heading(c, p.s)?;
            let (sin, cos) = theta.sin_cos();
            let tangential = dot(diff(point, p.point), Point::new(cos, sin));
            let tolerance =
                1e-10 * c.length().max(p.distance) + c.bounding_box()?.rounding_margin(c.length());
            if tangential.abs() <= tolerance {
                p.s = self.global_parameter(i, p.s);
                update(
                    &mut best,
                    SegmentProjection {
                        segment_index: i,
                        projection: p,
                    },
                );
            }
            if i == last {
                break;
            }
            i = (i + 1) % self.segments().len();
        }
        Ok(best)
    }

    /// Find normal coordinates on the complete list.
    pub fn find_st(&self, point: Point) -> Result<Option<SegmentProjection>, Error> {
        self.find_st_in_segments(point, 0, self.segments().len() - 1)
    }

    fn check_segment_range(&self, first: usize, last: usize) -> Result<(), Error> {
        let n = self.segments().len();
        if first >= n || last >= n || (first > last && !self.is_closed(Continuity::G0)?) {
            return Err(Error::ParameterOutOfRange);
        }
        Ok(())
    }

    /// Evaluate a geometrically closed curve periodically for any finite
    /// arc length, leaving the ordinary strict sample domain unchanged.
    pub fn sample_wrapped(&self, s: f64) -> Result<crate::CurveSample, Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if !self.is_closed(Continuity::G0)? {
            return Err(Error::ParameterOutOfRange);
        }
        self.sample(s.rem_euclid(self.length()))
    }

    /// Trim a closed curve along its positive traversal, possibly across
    /// the seam. Both endpoints must lie in [0, length()].
    /// Equal endpoints give an empty interval, not a full revolution.
    pub fn trimmed_closed(&self, start: f64, end: f64) -> Result<Self, Error> {
        self.locate(start)?;
        self.locate(end)?;
        if !self.is_closed(self.continuity())? {
            return Err(Error::ParameterOutOfRange);
        }
        if start <= end {
            return self.trimmed(start, end);
        }
        let mut segments = Vec::new();
        if start < self.length() {
            segments.extend_from_slice(self.trimmed(start, self.length())?.segments());
        }
        if end > 0. {
            segments.extend_from_slice(self.trimmed(0., end)?.segments());
        }
        Self::new(segments, self.continuity())
    }
}

fn update(best: &mut Option<SegmentProjection>, p: SegmentProjection) {
    if best.is_none_or(|b| {
        p.projection.distance < b.projection.distance
            || (p.projection.distance == b.projection.distance && p.projection.s < b.projection.s)
    }) {
        *best = Some(p);
    }
}
