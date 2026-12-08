//! Common evaluation interface for the curves in this Rust port.

use crate::{Clothoid, ClothoidSpline, CompositeCurve, CurveSample, Error, G2Curve, Point};

/// Common arc-length evaluation interface for individual and composite curves.
///
/// The parameter domain is always `[0, length()]`; headings are expressed
/// in radians and curvatures are signed.
pub trait ArcLengthCurve {
    fn length(&self) -> f64;
    fn sample(&self, s: f64) -> Result<CurveSample, Error>;

    fn position_at(&self, s: f64) -> Result<Point, Error> {
        Ok(self.sample(s)?.pose.position)
    }

    fn heading_at(&self, s: f64) -> Result<f64, Error> {
        Ok(self.sample(s)?.pose.heading)
    }

    fn curvature_at(&self, s: f64) -> Result<f64, Error> {
        Ok(self.sample(s)?.curvature)
    }

    fn start_sample(&self) -> Result<CurveSample, Error> {
        self.sample(0.0)
    }

    fn end_sample(&self) -> Result<CurveSample, Error> {
        self.sample(self.length())
    }
}

impl ArcLengthCurve for Clothoid {
    fn length(&self) -> f64 {
        Clothoid::length(self)
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        Clothoid::sample(self, s)
    }
    fn position_at(&self, s: f64) -> Result<Point, Error> {
        Clothoid::position_at(self, s)
    }
    fn heading_at(&self, s: f64) -> Result<f64, Error> {
        Clothoid::heading_at(self, s)
    }
    fn curvature_at(&self, s: f64) -> Result<f64, Error> {
        Clothoid::curvature_at(self, s)
    }
}

impl ArcLengthCurve for G2Curve {
    fn length(&self) -> f64 {
        G2Curve::length(self)
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        G2Curve::sample(self, s)
    }
}

impl ArcLengthCurve for CompositeCurve {
    fn length(&self) -> f64 {
        CompositeCurve::length(self)
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        CompositeCurve::sample(self, s)
    }
}

impl ArcLengthCurve for ClothoidSpline {
    fn length(&self) -> f64 {
        ClothoidSpline::length(self)
    }
    fn sample(&self, s: f64) -> Result<CurveSample, Error> {
        ClothoidSpline::sample(self, s)
    }
}
