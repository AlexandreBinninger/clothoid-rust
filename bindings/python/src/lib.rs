//! Python bindings to the independent Clothoids Rust port.
use clothoid_bindings::{Boundary, Curve as Inner, CurveError, Sample as Row, Segment};
use pyo3::{
    exceptions::{PyRuntimeError, PyValueError},
    prelude::*,
};

fn error(e: CurveError) -> PyErr {
    use CurveError::*;
    match e {
        NonFiniteInput | NegativeLength | ParameterOutOfRange | CoincidentEndpoints
        | InsufficientPoints | InvalidBounds | InvalidTolerance | InvalidScale => {
            PyValueError::new_err(e.to_string())
        }
        _ => PyRuntimeError::new_err(e.to_string()),
    }
}

/// Position, heading (radians) and signed curvature at an arc length.
#[pyclass(frozen, get_all, module = "clothoid_rust")]
struct Sample {
    x: f64,
    y: f64,
    heading: f64,
    curvature: f64,
}
impl From<Row> for Sample {
    fn from((x, y, heading, curvature): Row) -> Self {
        Self {
            x,
            y,
            heading,
            curvature,
        }
    }
}

/// Closest point and left-normal component of query minus projected point.
#[pyclass(frozen, get_all, module = "clothoid_rust")]
struct Projection {
    s: f64,
    x: f64,
    y: f64,
    distance: f64,
    lateral: f64,
}

/// Axis-aligned bounding box.
#[pyclass(frozen, get_all, module = "clothoid_rust")]
struct Bounds {
    min_x: f64,
    min_y: f64,
    max_x: f64,
    max_y: f64,
}

/// An arc-length-parameterized clothoid or composite clothoid spline.
#[pyclass(frozen, module = "clothoid_rust")]
struct Curve(Inner);

#[pymethods]
impl Curve {
    /// Create a clothoid. Heading is in radians; length must be nonnegative.
    #[new]
    #[pyo3(signature = (x, y, heading, k0, dk, length))]
    fn new(x: f64, y: f64, heading: f64, k0: f64, dk: f64, length: f64) -> PyResult<Self> {
        Inner::new(x, y, heading, k0, dk, length)
            .map(Self)
            .map_err(error)
    }
    /// Fit a single clothoid between (x, y, heading) endpoints.
    #[staticmethod]
    fn fit_g1(py: Python<'_>, start: (f64, f64, f64), end: (f64, f64, f64)) -> PyResult<Self> {
        py.detach(|| Inner::fit_g1(start, end))
            .map(Self)
            .map_err(error)
    }
    /// Fit three clothoids between (x, y, heading, curvature) endpoints.
    #[staticmethod]
    fn fit_g2(py: Python<'_>, start: Row, end: Row) -> PyResult<Self> {
        py.detach(|| Inner::fit_g2(start, end))
            .map(Self)
            .map_err(error)
    }
    /// Fit an open G2 spline through (x, y) points with zero end curvatures.
    #[staticmethod]
    fn spline(py: Python<'_>, points: Vec<(f64, f64)>) -> PyResult<Self> {
        py.detach(|| Inner::spline(&points, Boundary::Natural))
            .map(Self)
            .map_err(error)
    }
    /// Fit an open spline with prescribed endpoint headings in radians.
    #[staticmethod]
    fn spline_clamped(
        py: Python<'_>,
        points: Vec<(f64, f64)>,
        start_heading: f64,
        end_heading: f64,
    ) -> PyResult<Self> {
        py.detach(|| {
            Inner::spline(
                &points,
                Boundary::Clamped {
                    start_heading,
                    end_heading,
                },
            )
        })
        .map(Self)
        .map_err(error)
    }
    /// Fit a closed G2 spline through (x, y) points.
    #[staticmethod]
    fn spline_periodic(py: Python<'_>, points: Vec<(f64, f64)>) -> PyResult<Self> {
        py.detach(|| Inner::spline(&points, Boundary::Periodic))
            .map(Self)
            .map_err(error)
    }
    /// Total base arc length.
    #[getter]
    fn length(&self) -> f64 {
        self.0.length()
    }
    /// Sample at s in [0, length].
    fn sample(&self, s: f64) -> PyResult<Sample> {
        self.0.sample(s).map(Into::into).map_err(error)
    }
    /// Batch evaluate (x, y, heading, curvature) rows, releasing the GIL.
    fn sample_many(&self, py: Python<'_>, parameters: Vec<f64>) -> PyResult<Vec<Row>> {
        py.detach(|| self.0.sample_many(&parameters)).map_err(error)
    }
    /// ISO offset at base arc length s; positive distance is to the left.
    fn offset_position(&self, s: f64, distance: f64) -> PyResult<(f64, f64)> {
        self.0.offset_position(s, distance).map_err(error)
    }
    /// Project a point onto this finite curve.
    fn project(&self, py: Python<'_>, x: f64, y: f64) -> PyResult<Projection> {
        let (s, x, y, distance, lateral) = py.detach(|| self.0.project(x, y)).map_err(error)?;
        Ok(Projection {
            s,
            x,
            y,
            distance,
            lateral,
        })
    }
    /// Tight axis-aligned bounding box.
    fn bounds(&self) -> PyResult<Bounds> {
        let (min_x, min_y, max_x, max_y) = self.0.bounds().map_err(error)?;
        Ok(Bounds {
            min_x,
            min_y,
            max_x,
            max_y,
        })
    }
    /// Six-column rows (x, y, heading, k0, dk, length) for each clothoid.
    fn segments(&self) -> Vec<Segment> {
        self.0.segments()
    }
    /// Arc lengths of interpolation waypoints, empty for non-splines.
    fn waypoint_parameters(&self) -> Vec<f64> {
        self.0.waypoint_parameters().to_vec()
    }
}

/// Integrate cos and sin of a*t²/2 + b*t + c over t in [0, 1].
#[pyfunction]
fn fresnel(a: f64, b: f64, c: f64) -> PyResult<(f64, f64)> {
    clothoid_bindings::fresnel(a, b, c).map_err(error)
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Curve>()?;
    m.add_class::<Sample>()?;
    m.add_class::<Projection>()?;
    m.add_class::<Bounds>()?;
    m.add_function(wrap_pyfunction!(fresnel, m)?)?;
    Ok(())
}
