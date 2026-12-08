//! Transform, trim, offset and query a clothoid in the native Rust port.

use clothoid::{Clothoid, Point, Pose};

fn main() -> Result<(), clothoid::Error> {
    let curve = Clothoid::new(Pose::new(0., 0., 0.1), -0.2, 0.15, 6.)?;
    let portion = curve
        .trimmed(1., 5.)?
        .rotated(0.2, Point::default())?
        .translated(1., -0.5)?;
    let bounds = portion.bounding_box()?;
    let projection = portion.project(Point::new(3., 1.))?;
    let parallel = portion.offset(0.2)?;
    let crossing = Clothoid::segment(Pose::new(3., -4., std::f64::consts::FRAC_PI_2), 8.)?;

    println!("Bounds: ({:?}, {:?})", bounds.min(), bounds.max());
    println!("Closest point: {projection:?}");
    println!("Parallel length: {}", parallel.length());
    println!("Intersections: {:?}", portion.intersections(&crossing)?);
    Ok(())
}
