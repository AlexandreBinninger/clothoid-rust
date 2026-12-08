//! WebAssembly bindings to the independent Clothoids Rust port.
use clothoid_bindings::{Boundary, Curve as Inner, CurveError};
use wasm_bindgen::prelude::*;

fn error(e: CurveError) -> JsError {
    JsError::new(&e.to_string())
}

fn pose(v: &[f64]) -> Result<(f64, f64, f64), JsError> {
    match v {
        [x, y, heading] => Ok((*x, *y, *heading)),
        _ => Err(JsError::new("expected [x, y, heading]")),
    }
}
fn state(v: &[f64]) -> Result<(f64, f64, f64, f64), JsError> {
    match v {
        [x, y, heading, curvature] => Ok((*x, *y, *heading, *curvature)),
        _ => Err(JsError::new("expected [x, y, heading, curvature]")),
    }
}
fn points(v: &[f64]) -> Result<Vec<(f64, f64)>, JsError> {
    let (pairs, tail) = v.as_chunks::<2>();
    if !tail.is_empty() {
        return Err(JsError::new("expected flattened x, y pairs"));
    }
    Ok(pairs.iter().map(|&[x, y]| (x, y)).collect())
}

/// Position, tangent heading (radians) and signed curvature.
#[wasm_bindgen]
pub struct Sample {
    #[wasm_bindgen(readonly)]
    pub x: f64,
    #[wasm_bindgen(readonly)]
    pub y: f64,
    #[wasm_bindgen(readonly)]
    pub heading: f64,
    #[wasm_bindgen(readonly)]
    pub curvature: f64,
}
/// Closest point, distance and left-normal component of the query displacement.
#[wasm_bindgen]
pub struct Projection {
    #[wasm_bindgen(readonly)]
    pub s: f64,
    #[wasm_bindgen(readonly)]
    pub x: f64,
    #[wasm_bindgen(readonly)]
    pub y: f64,
    #[wasm_bindgen(readonly)]
    pub distance: f64,
    #[wasm_bindgen(readonly)]
    pub lateral: f64,
}
/// Tight axis-aligned bounding box.
#[wasm_bindgen]
pub struct Bounds {
    #[wasm_bindgen(readonly)]
    pub min_x: f64,
    #[wasm_bindgen(readonly)]
    pub min_y: f64,
    #[wasm_bindgen(readonly)]
    pub max_x: f64,
    #[wasm_bindgen(readonly)]
    pub max_y: f64,
}

/// A clothoid or composite clothoid spline parameterized by arc length.
#[wasm_bindgen]
pub struct Curve(Inner);

#[wasm_bindgen]
impl Curve {
    /// Create a clothoid. Heading is in radians, length is nonnegative.
    #[wasm_bindgen(constructor)]
    pub fn new(
        x: f64,
        y: f64,
        heading: f64,
        k0: f64,
        dk: f64,
        length: f64,
    ) -> Result<Curve, JsError> {
        Inner::new(x, y, heading, k0, dk, length)
            .map(Self)
            .map_err(error)
    }
    /// Fit a single clothoid between two [x, y, heading] poses.
    #[wasm_bindgen(js_name = fitG1)]
    pub fn fit_g1(start: &[f64], end: &[f64]) -> Result<Curve, JsError> {
        Inner::fit_g1(pose(start)?, pose(end)?)
            .map(Self)
            .map_err(error)
    }
    /// Fit three clothoids between [x, y, heading, curvature] states.
    #[wasm_bindgen(js_name = fitG2)]
    pub fn fit_g2(start: &[f64], end: &[f64]) -> Result<Curve, JsError> {
        Inner::fit_g2(state(start)?, state(end)?)
            .map(Self)
            .map_err(error)
    }
    /// Zero-end-curvature G2 spline through flattened [x0, y0, x1, y1, ...].
    pub fn spline(xy: &[f64]) -> Result<Curve, JsError> {
        Inner::spline(&points(xy)?, Boundary::Natural)
            .map(Self)
            .map_err(error)
    }
    /// Open G2 spline with prescribed end headings, in radians.
    #[wasm_bindgen(js_name = splineClamped)]
    pub fn spline_clamped(
        xy: &[f64],
        start_heading: f64,
        end_heading: f64,
    ) -> Result<Curve, JsError> {
        Inner::spline(
            &points(xy)?,
            Boundary::Clamped {
                start_heading,
                end_heading,
            },
        )
        .map(Self)
        .map_err(error)
    }
    /// Closed G2 spline through flattened coordinate pairs.
    #[wasm_bindgen(js_name = splinePeriodic)]
    pub fn spline_periodic(xy: &[f64]) -> Result<Curve, JsError> {
        Inner::spline(&points(xy)?, Boundary::Periodic)
            .map(Self)
            .map_err(error)
    }
    /// Total base arc length.
    #[wasm_bindgen(getter)]
    pub fn length(&self) -> f64 {
        self.0.length()
    }
    /// Evaluate a sample at s in [0, length].
    pub fn sample(&self, s: f64) -> Result<Sample, JsError> {
        let (x, y, heading, curvature) = self.0.sample(s).map_err(error)?;
        Ok(Sample {
            x,
            y,
            heading,
            curvature,
        })
    }
    /// Batch output is a flat Float64Array with four numbers per sample:
    /// x, y, heading, curvature.
    #[wasm_bindgen(js_name = sampleMany)]
    pub fn sample_many(&self, parameters: &[f64]) -> Result<Vec<f64>, JsError> {
        Ok(self
            .0
            .sample_many(parameters)
            .map_err(error)?
            .into_iter()
            .flat_map(|(x, y, h, k)| [x, y, h, k])
            .collect())
    }
    /// ISO offset at base arc length s, as [x, y]. Positive is left.
    #[wasm_bindgen(js_name = offsetPosition)]
    pub fn offset_position(&self, s: f64, distance: f64) -> Result<Vec<f64>, JsError> {
        let (x, y) = self.0.offset_position(s, distance).map_err(error)?;
        Ok(vec![x, y])
    }
    /// Project a point onto this finite curve.
    pub fn project(&self, x: f64, y: f64) -> Result<Projection, JsError> {
        let (s, x, y, distance, lateral) = self.0.project(x, y).map_err(error)?;
        Ok(Projection {
            s,
            x,
            y,
            distance,
            lateral,
        })
    }
    pub fn bounds(&self) -> Result<Bounds, JsError> {
        let (min_x, min_y, max_x, max_y) = self.0.bounds().map_err(error)?;
        Ok(Bounds {
            min_x,
            min_y,
            max_x,
            max_y,
        })
    }
    /// Flat rows of six numbers: x, y, heading, k0, dk, length.
    pub fn segments(&self) -> Vec<f64> {
        self.0
            .segments()
            .into_iter()
            .flat_map(|(x, y, h, k, d, l)| [x, y, h, k, d, l])
            .collect()
    }
    /// Arc lengths of interpolation waypoints, empty for non-splines.
    #[wasm_bindgen(js_name = waypointParameters)]
    pub fn waypoint_parameters(&self) -> Vec<f64> {
        self.0.waypoint_parameters().to_vec()
    }
}

/// Integrals of cos and sin of a*t²/2 + b*t + c over [0, 1].
#[wasm_bindgen]
pub fn fresnel(a: f64, b: f64, c: f64) -> Result<Vec<f64>, JsError> {
    let (cos, sin) = clothoid_bindings::fresnel(a, b, c).map_err(error)?;
    Ok(vec![cos, sin])
}
