//! Additional upstream line, circle, biarc and forward constructors.

use clothoid::{Biarc, Clothoid, CompositeCurve, Point, Pose};

fn main() -> Result<(), clothoid::Error> {
    let start = Pose::new(0., 0., 0.2);
    let target = Point::new(2., 1.);
    let forward = Clothoid::fit_forward(start, 0.15, target)?;
    println!(
        "Forward: length {}, initial curvature {}, final heading {}",
        forward.length(),
        forward.initial_curvature(),
        forward.end()?.pose.heading
    );
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.5),
        Point::new(2.5, 0.8),
    ];
    let circle = Clothoid::fit_circle_three_points(points[0], points[1], points[2])?;
    let biarc = Biarc::fit_three_points(points[0], points[1], points[2])?;
    println!(
        "Circle length: {}, biarc length: {}",
        circle.length(),
        biarc.length()
    );
    let spline = CompositeCurve::interpolate_g1(&points)?;
    println!(
        "G1 list: {} clothoids, length {}",
        spline.segments().len(),
        spline.length()
    );
    Ok(())
}
