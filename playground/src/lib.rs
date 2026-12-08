//! Thin WebAssembly bridge for the browser examples. All geometry is
//! computed by the native library; JavaScript only renders the results.
//! No external dependencies or raw pointer inputs.

use clothoid::{Clothoid, ClothoidSpline, CurveSample, Error, Point, Pose, SplineBoundary};
use std::cell::RefCell;

const HEADER: usize = 12;
const SAMPLES: usize = 240;
const MAX_WAYPOINTS: usize = 12;

thread_local! {
    static DATA: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
    static MESSAGE: RefCell<String> = const { RefCell::new(String::new()) };
    static WAYPOINTS: RefCell<Vec<Point>> = const { RefCell::new(Vec::new()) };
}

// The ABI is synchronous: the browser copies a packet before calling
// another export. The pointers refer to Rust-owned buffers; JavaScript
// never supplies pointers for Rust to dereference.
#[unsafe(no_mangle)]
pub extern "C" fn packet_ptr() -> usize {
    DATA.with(|v| v.borrow().as_ptr() as usize)
}

#[unsafe(no_mangle)]
pub extern "C" fn packet_len() -> usize {
    DATA.with(|v| v.borrow().len())
}

#[unsafe(no_mangle)]
pub extern "C" fn error_ptr() -> usize {
    MESSAGE.with(|v| v.borrow().as_ptr() as usize)
}

#[unsafe(no_mangle)]
pub extern "C" fn error_len() -> usize {
    MESSAGE.with(|v| v.borrow().len())
}

fn finish(result: Result<Vec<f64>, Error>) -> i32 {
    match result {
        Ok(values) => {
            DATA.with(|v| *v.borrow_mut() = values);
            MESSAGE.with(|v| v.borrow_mut().clear());
            0
        }
        Err(error) => {
            DATA.with(|v| v.borrow_mut().clear());
            MESSAGE.with(|v| *v.borrow_mut() = error.to_string());
            1
        }
    }
}

/// Packet header, then five numbers per base sample and three per
/// offset sample. The segment id lets the renderer color the pieces.
fn packet(
    segments: &[Clothoid],
    selected_s: f64,
    selected: CurveSample,
    offset: Option<f64>,
    distance: f64,
    lateral: f64,
) -> Result<Vec<f64>, Error> {
    let length: f64 = segments.iter().map(Clothoid::length).sum();
    if !length.is_finite() || length <= 0. {
        return Err(Error::NumericalRange);
    }
    let mut base = Vec::with_capacity(5 * (SAMPLES + segments.len() * 20));
    let mut parallel = Vec::new();
    let mut begin = 0.;
    for (j, curve) in segments.iter().enumerate() {
        let n = ((SAMPLES as f64 * (curve.length() / length)).ceil() as usize).clamp(16, SAMPLES);
        for i in 0..=n {
            let s = curve.length() * (i as f64 / n as f64);
            let sample = curve.sample(s)?;
            let p = sample.pose.position;
            base.extend([begin + s, p.x, p.y, sample.curvature, j as f64]);
            if let Some(d) = offset {
                let p = curve.offset_position_at(s, d)?;
                parallel.extend([begin + s, p.x, p.y]);
            }
        }
        begin += curve.length();
    }
    let p = selected.pose.position;
    let mut packet = Vec::with_capacity(HEADER + base.len() + parallel.len());
    packet.extend([
        1., // ABI version
        (base.len() / 5) as f64,
        (parallel.len() / 3) as f64,
        length,
        selected_s,
        p.x,
        p.y,
        selected.pose.heading,
        selected.curvature,
        distance,
        lateral,
        segments.len() as f64,
    ]);
    packet.extend(base);
    packet.extend(parallel);
    Ok(packet)
}

fn curve(k0: f64, rate: f64, length: f64, theta: f64) -> Result<Clothoid, Error> {
    if length <= 0. {
        return Err(Error::ParameterOutOfRange);
    }
    Clothoid::new(Pose::new(0., 0., theta), k0, rate, length)
}

#[unsafe(no_mangle)]
pub extern "C" fn explore(
    k0: f64,
    rate: f64,
    length: f64,
    theta: f64,
    fraction: f64,
    offset: f64,
) -> i32 {
    finish((|| {
        let c = curve(k0, rate, length, theta)?;
        let s = c.length() * fraction;
        packet(&[c], s, c.sample(s)?, Some(offset), 0., 0.)
    })())
}

#[unsafe(no_mangle)]
pub extern "C" fn hermite(
    x0: f64,
    y0: f64,
    theta0: f64,
    x1: f64,
    y1: f64,
    theta1: f64,
    fraction: f64,
) -> i32 {
    finish((|| {
        let c = Clothoid::fit_g1(Pose::new(x0, y0, theta0), Pose::new(x1, y1, theta1))?;
        let s = c.length() * fraction;
        packet(&[c], s, c.sample(s)?, None, 0., 0.)
    })())
}

#[unsafe(no_mangle)]
pub extern "C" fn reset_waypoints() {
    WAYPOINTS.with(|v| v.borrow_mut().clear());
}

#[unsafe(no_mangle)]
pub extern "C" fn add_waypoint(x: f64, y: f64) -> i32 {
    WAYPOINTS.with(|v| {
        let mut points = v.borrow_mut();
        if points.len() >= MAX_WAYPOINTS || !x.is_finite() || !y.is_finite() {
            return 1;
        }
        points.push(Point::new(x, y));
        0
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn spline(boundary: u32, theta0: f64, theta1: f64, fraction: f64) -> i32 {
    finish((|| {
        let condition = match boundary {
            0 => SplineBoundary::Natural,
            1 => SplineBoundary::Clamped {
                start_heading: theta0,
                end_heading: theta1,
            },
            2 => SplineBoundary::Periodic,
            _ => return Err(Error::ParameterOutOfRange),
        };
        let spline = WAYPOINTS
            .with(|v| ClothoidSpline::interpolate_with_boundary(&v.borrow(), condition))?;
        let s = spline.length() * fraction;
        packet(spline.segments(), s, spline.sample(s)?, None, 0., 0.)
    })())
}

#[unsafe(no_mangle)]
pub extern "C" fn projection(k0: f64, rate: f64, length: f64, theta: f64, qx: f64, qy: f64) -> i32 {
    finish((|| {
        let c = curve(k0, rate, length, theta)?;
        let p = c.project(Point::new(qx, qy))?;
        packet(&[c], p.s, c.sample(p.s)?, None, p.distance, p.lateral)
    })())
}
