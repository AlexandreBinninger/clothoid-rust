//! Shared, language-neutral adapters. The core crate owns all geometry.
#![forbid(unsafe_code)]

use clothoid::{
    Clothoid, ClothoidSpline, CompositeCurve, CurveSample, Error, Point, Pose, SplineBoundary,
};

pub type Sample = (f64, f64, f64, f64);
pub type Segment = (f64, f64, f64, f64, f64, f64);
pub type Projection = (f64, f64, f64, f64, f64);
pub type Bounds = (f64, f64, f64, f64);

#[derive(Clone)]
enum Geometry {
    Single(Clothoid),
    Composite(CompositeCurve),
}

#[derive(Clone)]
pub struct Curve {
    geometry: Geometry,
    waypoints: Vec<f64>,
}

fn pose((x, y, heading): (f64, f64, f64)) -> Pose {
    Pose::new(x, y, heading)
}
fn state((x, y, heading, curvature): Sample) -> CurveSample {
    CurveSample {
        pose: Pose::new(x, y, heading),
        curvature,
    }
}
fn sample(v: CurveSample) -> Sample {
    (
        v.pose.position.x,
        v.pose.position.y,
        v.pose.heading,
        v.curvature,
    )
}

impl Curve {
    fn single(curve: Clothoid) -> Self {
        Self {
            geometry: Geometry::Single(curve),
            waypoints: vec![],
        }
    }
    pub fn new(x: f64, y: f64, heading: f64, k0: f64, dk: f64, length: f64) -> Result<Self, Error> {
        Ok(Self::single(Clothoid::new(
            Pose::new(x, y, heading),
            k0,
            dk,
            length,
        )?))
    }
    pub fn fit_g1(start: (f64, f64, f64), end: (f64, f64, f64)) -> Result<Self, Error> {
        Ok(Self::single(Clothoid::fit_g1(pose(start), pose(end))?))
    }
    pub fn fit_g2(start: Sample, end: Sample) -> Result<Self, Error> {
        Ok(Self {
            geometry: Geometry::Composite(
                clothoid::fit_g2(state(start), state(end))?.as_composite()?,
            ),
            waypoints: vec![],
        })
    }
    pub fn spline(points: &[(f64, f64)], boundary: SplineBoundary) -> Result<Self, Error> {
        let points: Vec<_> = points.iter().map(|&(x, y)| Point::new(x, y)).collect();
        let spline = ClothoidSpline::interpolate_with_boundary(&points, boundary)?;
        let waypoints = spline.waypoint_parameters().to_vec();
        Ok(Self {
            geometry: Geometry::Composite(spline.into_composite()),
            waypoints,
        })
    }
    pub fn length(&self) -> f64 {
        match &self.geometry {
            Geometry::Single(c) => c.length(),
            Geometry::Composite(c) => c.length(),
        }
    }
    pub fn sample(&self, s: f64) -> Result<Sample, Error> {
        Ok(sample(match &self.geometry {
            Geometry::Single(c) => c.sample(s),
            Geometry::Composite(c) => c.sample(s),
        }?))
    }
    pub fn sample_many(&self, parameters: &[f64]) -> Result<Vec<Sample>, Error> {
        parameters.iter().map(|&s| self.sample(s)).collect()
    }
    /// ISO offset evaluated at the base arc length, not offset arc length.
    pub fn offset_position(&self, s: f64, d: f64) -> Result<(f64, f64), Error> {
        let p = match &self.geometry {
            Geometry::Single(c) => c.offset_position_at(s, d),
            Geometry::Composite(c) => c.offset_position_at(s, d),
        }?;
        Ok((p.x, p.y))
    }
    pub fn bounds(&self) -> Result<Bounds, Error> {
        let b = match &self.geometry {
            Geometry::Single(c) => c.bounding_box(),
            Geometry::Composite(c) => c.bounding_box(),
        }?;
        Ok((b.min().x, b.min().y, b.max().x, b.max().y))
    }
    pub fn project(&self, x: f64, y: f64) -> Result<Projection, Error> {
        let point = Point::new(x, y);
        let p = match &self.geometry {
            Geometry::Single(c) => c.project(point),
            Geometry::Composite(c) => c.project(point),
        }?;
        Ok((p.s, p.point.x, p.point.y, p.distance, p.lateral))
    }
    pub fn segments(&self) -> Vec<Segment> {
        let curves = match &self.geometry {
            Geometry::Single(c) => std::slice::from_ref(c),
            Geometry::Composite(c) => c.segments(),
        };
        curves
            .iter()
            .map(|c| {
                let p = c.start();
                (
                    p.position.x,
                    p.position.y,
                    p.heading,
                    c.initial_curvature(),
                    c.curvature_rate(),
                    c.length(),
                )
            })
            .collect()
    }
    pub fn waypoint_parameters(&self) -> &[f64] {
        &self.waypoints
    }
}

pub use clothoid::{Error as CurveError, SplineBoundary as Boundary};
pub fn fresnel(a: f64, b: f64, c: f64) -> Result<(f64, f64), Error> {
    let p = clothoid::fresnel::generalized(a, b, c)?;
    Ok((p.cos, p.sin))
}
