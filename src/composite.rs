//! Shared arc-length indexing and continuity validation for clothoid lists,
//! the Rust counterpart of the upstream Clothoids list abstraction.

use crate::{AabbTree, Clothoid, CurveSample, Error, G2Curve, fit::relative_angle};
use std::sync::{Arc, OnceLock};

/// Required geometric continuity between consecutive segments.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Continuity {
    /// Matching positions.
    G0,
    /// Matching positions and tangent directions.
    G1,
    /// Matching positions, tangent directions and signed curvatures.
    G2,
}

/// An immutable, validated sequence of positive-length clothoid segments.
///
/// Segment selection by global arc length is O(log n). At an exact
/// interior join, sampling returns the end of the preceding segment.
/// Heading continuity is checked modulo 2π. Geometric queries share a
/// lazily built segment AABB hierarchy.
#[derive(Debug, Clone)]
pub struct CompositeCurve {
    segments: Vec<Clothoid>,
    ends: Vec<f64>,
    continuity: Continuity,
    // Lazy, immutable cache shared by clones. Geometry equality does not
    // depend on whether the spatial index has been built.
    spatial: Arc<OnceLock<Result<AabbTree, Error>>>,
}

impl PartialEq for CompositeCurve {
    fn eq(&self, other: &Self) -> bool {
        self.segments == other.segments
            && self.ends == other.ends
            && self.continuity == other.continuity
    }
}

const JOIN_TOLERANCE: f64 = 1e-10;

impl CompositeCurve {
    /// Construct a nonempty list, checking every join against `continuity`.
    ///
    /// Position errors are normalized by the larger adjacent arc length,
    /// curvature errors by the smaller adjacent arc length, and tangent
    /// errors are measured in radians. Each must be at most 1e-10.
    /// Disconnected or zero-length segments are rejected.
    pub fn new(
        segments: impl IntoIterator<Item = Clothoid>,
        continuity: Continuity,
    ) -> Result<Self, Error> {
        let segments: Vec<_> = segments.into_iter().collect();
        if segments.is_empty() {
            return Err(Error::EmptyCurve);
        }
        let mut ends = Vec::with_capacity(segments.len());
        let mut total = 0.0;
        for (i, segment) in segments.iter().enumerate() {
            if segment.length() == 0.0 {
                return Err(Error::ZeroLengthSegment { index: i });
            }
            if i > 0 && !join_matches(&segments[i - 1], segment, continuity)? {
                return Err(Error::DiscontinuousJoin { index: i });
            }
            let next = total + segment.length();
            if !next.is_finite() || next <= total {
                return Err(Error::NumericalRange);
            }
            ends.push(next);
            total = next;
        }
        // Validate the final endpoint as well (it is not tested by a join).
        segments.last().ok_or(Error::EmptyCurve)?.end()?;
        Ok(Self {
            segments,
            ends,
            continuity,
            spatial: Arc::new(OnceLock::new()),
        })
    }

    /// Lazily build the segment AABB hierarchy on first use and reuse it
    /// for subsequent queries. Clones share this immutable cache; new
    /// transformed or trimmed curves acquire a fresh index.
    pub fn spatial_index(&self) -> Result<&AabbTree, Error> {
        self.spatial
            .get_or_init(|| {
                let boxes = self
                    .segments
                    .iter()
                    .map(Clothoid::bounding_box)
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(AabbTree::from_boxes(&boxes))
            })
            .as_ref()
            .map_err(|error| *error)
    }

    /// Convert a validated segment-local arc length into a global one.
    /// Use the stored cumulative endpoint at joins to avoid rounding drift.
    pub(crate) fn global_parameter(&self, index: usize, local: f64) -> f64 {
        if local == self.segments[index].length() {
            self.ends[index]
        } else {
            let begin = if index == 0 {
                0.0
            } else {
                self.ends[index - 1]
            };
            begin + local
        }
    }

    /// Construct a list from the three-clothoid G² Hermite solver.
    pub fn from_g2(curve: &G2Curve) -> Result<Self, Error> {
        Self::new(*curve.segments(), Continuity::G2)
    }

    /// Interpolate explicit waypoint poses using one G¹ clothoid per
    /// interval. Curvature need not be continuous at a waypoint.
    pub fn from_g1_poses(poses: &[crate::Pose]) -> Result<Self, Error> {
        if poses.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        let segments = poses
            .windows(2)
            .map(|p| Clothoid::fit_g1(p[0], p[1]))
            .collect::<Result<Vec<_>, _>>()?;
        Self::new(segments, Continuity::G1)
    }

    /// Interpolate points using the upstream ClothoidList G¹ construction:
    /// estimate each waypoint tangent using neighboring three-point
    /// biarcs, then fit one clothoid per interval.
    /// Repeating the initial point at the end imposes a shared seam tangent.
    pub fn interpolate_g1(points: &[crate::Point]) -> Result<Self, Error> {
        use crate::{Biarc, Pose};
        if points.len() < 2 {
            return Err(Error::InsufficientPoints);
        }
        if points.iter().any(|p| !p.is_finite()) {
            return Err(Error::NonFiniteInput);
        }
        if points.windows(2).any(|p| p[0] == p[1]) {
            return Err(Error::CoincidentEndpoints);
        }
        if points.len() == 2 {
            return Self::new(
                [Clothoid::segment_between(points[0], points[1])?],
                Continuity::G1,
            );
        }
        let mut headings = Vec::with_capacity(points.len());
        let mut first = 0.;
        let mut last = 0.;
        for (i, p) in points.windows(3).enumerate() {
            let b = Biarc::fit_three_points(p[0], p[1], p[2])?;
            if i == 0 {
                first = b.start().heading;
            }
            headings.push(b.arcs()[1].start().heading);
            last = b.end()?.pose.heading;
        }
        if points.first() == points.last() {
            let n = points.len();
            let seam = Biarc::fit_three_points(points[n - 2], points[0], points[1])?;
            first = seam.arcs()[1].start().heading;
            last = first;
        }
        headings.insert(0, first);
        headings.push(last);
        let poses: Vec<_> = points
            .iter()
            .zip(headings)
            .map(|(&position, heading)| Pose { position, heading })
            .collect();
        Self::from_g1_poses(&poses)
    }

    pub fn segments(&self) -> &[Clothoid] {
        &self.segments
    }

    /// The cumulative global arc length at the end of each segment.
    pub fn segment_ends(&self) -> &[f64] {
        &self.ends
    }

    /// The continuity level validated at construction.
    pub fn continuity(&self) -> Continuity {
        self.continuity
    }

    pub fn length(&self) -> f64 {
        self.ends[self.ends.len() - 1]
    }

    /// Return the segment index and local arc length for a global parameter.
    pub fn locate(&self, s: f64) -> Result<(usize, f64), Error> {
        if !s.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        if s < 0.0 || s > self.length() {
            return Err(Error::ParameterOutOfRange);
        }
        let index = self.ends.partition_point(|&end| end < s);
        let begin = if index == 0 {
            0.0
        } else {
            self.ends[index - 1]
        };
        let local = if s == self.ends[index] {
            self.segments[index].length()
        } else {
            (s - begin).min(self.segments[index].length())
        };
        Ok((index, local))
    }

    pub fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        let (index, local) = self.locate(s)?;
        self.segments[index].sample(local)
    }

    pub fn start(&self) -> CurveSample {
        let first = &self.segments[0];
        CurveSample {
            pose: first.start(),
            curvature: first.initial_curvature(),
        }
    }

    pub fn end(&self) -> Result<CurveSample, Error> {
        self.segments[self.segments.len() - 1].end()
    }

    /// Check whether the last segment joins the first at the requested
    /// continuity level (independently of the interior continuity).
    pub fn is_closed(&self, continuity: Continuity) -> Result<bool, Error> {
        join_matches(
            &self.segments[self.segments.len() - 1],
            &self.segments[0],
            continuity,
        )
    }

    /// Reverse traversal without changing the geometric locus.
    pub fn reversed(&self) -> Result<Self, Error> {
        let reversed: Result<Vec<_>, _> =
            self.segments.iter().rev().map(Clothoid::reversed).collect();
        Self::new(reversed?, self.continuity)
    }
}

fn join_matches(left: &Clothoid, right: &Clothoid, continuity: Continuity) -> Result<bool, Error> {
    let a = left.end()?;
    let b = right.start();
    let scale = left.length().max(right.length());
    let error = ((a.pose.position.x - b.position.x) / scale)
        .hypot((a.pose.position.y - b.position.y) / scale);
    if error > JOIN_TOLERANCE {
        return Ok(false);
    }
    if continuity >= Continuity::G1
        && relative_angle(a.pose.heading, b.heading).abs() > JOIN_TOLERANCE
    {
        return Ok(false);
    }
    if continuity >= Continuity::G2
        && (a.curvature - right.initial_curvature()).abs() * left.length().min(right.length())
            > JOIN_TOLERANCE
    {
        return Ok(false);
    }
    Ok(true)
}
