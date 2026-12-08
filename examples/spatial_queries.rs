//! Spatially accelerated queries over a multi-point clothoid spline.

use clothoid::{BoundingBox, Clothoid, ClothoidSpline, CompositeCurve, Continuity, Point, Pose};

fn main() -> Result<(), clothoid::Error> {
    let points: Vec<_> = (0..=1024)
        .map(|i| {
            let x = i as f64 * 0.15;
            Point::new(x, 2.0 * (x * 0.05).sin())
        })
        .collect();
    let spline = ClothoidSpline::interpolate(&points)?;
    let curve = spline.as_composite();

    // Lazy, immutable index. Both projection and intersection reuse it.
    let index = curve.spatial_index()?;
    println!(
        "{} segments, {} AABB nodes, {} levels",
        index.len(),
        index.node_count(),
        index.height()
    );

    let region = BoundingBox::new(Point::new(48., -2.5), Point::new(52., 2.5))?;
    println!(
        "{} candidate segments overlap the region",
        index.query(&region).len()
    );

    let projection = curve.project(Point::new(50., 3.0))?;
    println!("Closest point: {projection:?}");

    let line = Clothoid::segment(Pose::new(50., -5., std::f64::consts::FRAC_PI_2), 10.)?;
    let other = CompositeCurve::new([line], Continuity::G2)?;
    println!("Intersections: {:?}", curve.intersections(&other)?);
    Ok(())
}
