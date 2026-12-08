//! Native Rust port of the original [Clothoids](https://github.com/ebertolazzi/Clothoids)
//! library by **Enrico Bertolazzi and Marco Frego**.
//!
//! Their original algorithms and mathematical research are the foundation
//! of this port. We are grateful to them and the upstream contributors.
//! This is an independent port, not an official distribution of Clothoids.
//!
//! Planar clothoids (Euler spirals) are parameterized by arc length.
//!
//! Curvature varies linearly with arc length: `k(s) = k0 + dk * s`.
//! All angles are in radians. Positive curvature turns counterclockwise.
//! ISO offsets are positive to the left; negate the distance for SAE.
//! Use one consistent length unit throughout. Fitting and geometric
//! queries can return errors for ill-conditioned or unresolved inputs.
//! See the repository's release and numerical guides for the supported
//! domain and tolerance conventions.
//!
//! ```
//! use clothoid::{Clothoid, Pose};
//!
//! let curve = Clothoid::new(Pose::new(0.0, 0.0, 0.0), 0.0, 0.1, 5.0)?;
//! let end = curve.end()?;
//! assert!((end.curvature - 0.5).abs() < 1e-12);
//! # Ok::<(), clothoid::Error>(())
//! ```
//!
//! # Please cite the original authors
//!
//! If you use this port, please give scientific credit to Bertolazzi and
//! Frego and cite their relevant papers. No citation of this Rust port is requested:
//!
//! - [G¹ fitting with clothoids (2015)](https://doi.org/10.1002/mma.3114).
//! - [On the G² Hermite interpolation problem with clothoids (2018)](https://doi.org/10.1016/j.cam.2018.03.029).
//! - [Interpolating clothoid splines with curvature continuity (2018)](https://doi.org/10.1002/mma.4700).
//!
//! - [Piazza, Bertolazzi and Frego, three-point Dubins optimization (2024)](https://doi.org/10.3390/a17080350).
//!
//! The [full bibliography and acknowledgements](https://github.com/AlexandreBinninger/clothoid-rust)
//! are available in the repository.

#![forbid(unsafe_code)]

mod aabb;
mod arc_length;
mod biarc;
mod bounding_triangle;
mod composite;
mod constructors;
mod curve;
mod curve_table;
mod differential;
mod dubins;
mod dubins_angles;
mod fit;
mod forward;
pub mod fresnel;
mod fresnel_polynomials;
mod g2;
mod g2_alternatives;
mod g2_upstream;
mod geometry;
mod intersection;
mod offset;
mod polyline;
mod projection;
mod projection_windows;
mod query;
mod range_query;
mod sampling;
mod spline;

pub use aabb::AabbTree;
pub use arc_length::ArcLengthCurve;
pub use biarc::{Biarc, BiarcObjective, BiarcSpline};
pub use composite::{CompositeCurve, Continuity};
pub use curve::{Clothoid, CurveSample, Point, Pose};
pub use differential::{CurveDerivatives, OffsetDerivatives};
pub use dubins::{Dubins, Dubins3p, DubinsType};
pub use fit::{FitParameterDerivatives, G1FitDerivatives};
pub use g2::{G2Curve, fit_g2};
pub use g2_alternatives::{fit_g2_clc, fit_g2_two_arc};
pub use g2_upstream::{fit_g2_fixed_lengths, fit_g2_with_angle_limits};
pub use geometry::BoundingBox;
pub use intersection::Intersection;
pub use offset::{CompositeOffsetCurve, OffsetCurve};
pub use polyline::PolyLine;
pub use projection::Projection;
pub use range_query::SegmentProjection;
pub use spline::{ClothoidSpline, SmoothingResult, SplineBoundary, SplineMethod, SplineObjective};

/// Errors returned by curve construction, evaluation and fitting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// An input was NaN or infinite.
    NonFiniteInput,
    /// A length was negative.
    NegativeLength,
    /// An arc-length parameter was outside the curve's domain.
    ParameterOutOfRange,
    /// An arc-length/curvature profile needs equal-sized arrays and increasing knots.
    InvalidProfile,
    /// Sample count must be positive and within the bounded search budget.
    InvalidSampleCount,
    /// Invalid clothoid table syntax or endpoint-record structure.
    InvalidCurveTable,
    /// The endpoints of a fitting problem coincide.
    CoincidentEndpoints,
    /// An intermediate result exceeds the supported numerical range.
    NumericalRange,
    /// An iterative fitting algorithm did not find a valid solution.
    NoConvergence,
    /// A composite curve needs at least one segment.
    EmptyCurve,
    /// A segment of a composite curve has zero length.
    ZeroLengthSegment { index: usize },
    /// Adjacent segments fail the requested geometric continuity.
    /// The index identifies the segment on the right of the join.
    DiscontinuousJoin { index: usize },
    /// Too few points for the requested spline boundary condition.
    InsufficientPoints,
    /// A maximum absolute curvature must be strictly positive.
    InvalidCurvatureBound,
    /// A uniform scale factor must be strictly positive.
    InvalidScale,
    /// Invalid bounding box or expansion margin.
    InvalidBounds,
    /// A parallel curve has a cusp or collapsed length.
    SingularOffset,
    /// Query tolerances must be finite and strictly positive.
    InvalidTolerance,
    /// A bounded geometric query exhausted its work or numerical resolution.
    QueryLimit,
    /// The curves overlap along an interval, so contact is not isolated.
    NonIsolatedIntersection,
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ZeroLengthSegment { index } => {
                return write!(f, "segment {index} has zero length");
            }
            Self::DiscontinuousJoin { index } => {
                return write!(f, "continuity violation before segment {index}");
            }
            _ => {}
        }
        f.write_str(match self {
            Self::NonFiniteInput => "all inputs must be finite",
            Self::NegativeLength => "curve length must be nonnegative",
            Self::ParameterOutOfRange => "arc length must lie in [0, length]",
            Self::InvalidProfile => {
                "curvature profile needs equal-sized arrays and increasing knots"
            }
            Self::InvalidSampleCount => {
                "sample count must be positive and within the search budget"
            }
            Self::InvalidCurveTable => "invalid clothoid table",
            Self::CoincidentEndpoints => "fitting requires distinct endpoints",
            Self::NumericalRange => "calculation exceeds the supported numerical range",
            Self::NoConvergence => "fitting did not converge to a valid solution",
            Self::EmptyCurve => "a composite curve needs at least one segment",
            Self::InsufficientPoints => "not enough points for the spline boundary condition",
            Self::InvalidCurvatureBound => "maximum curvature must be strictly positive",
            Self::InvalidScale => "scale factor must be strictly positive",
            Self::InvalidBounds => "invalid bounds or expansion margin",
            Self::SingularOffset => "parallel curve has a cusp or collapses",
            Self::InvalidTolerance => "query tolerance must be strictly positive",
            Self::QueryLimit => "geometric query reached its work or numerical resolution limit",
            Self::NonIsolatedIntersection => "curves have a non-isolated overlap",
            Self::ZeroLengthSegment { .. } | Self::DiscontinuousJoin { .. } => unreachable!(),
        })
    }
}

impl std::error::Error for Error {}
