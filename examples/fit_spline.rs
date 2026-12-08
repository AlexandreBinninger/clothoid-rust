//! Interpolate waypoints and export a curvature-continuous spline to CSV.

use clothoid::{ClothoidSpline, Point};

fn main() -> Result<(), clothoid::Error> {
    let points = [
        Point::new(0.0, 0.0),
        Point::new(1.0, 0.5),
        Point::new(2.5, 1.2),
        Point::new(4.0, 0.3),
        Point::new(5.0, 0.6),
    ];
    let spline = ClothoidSpline::interpolate(&points)?;
    eprintln!(
        "Method: {:?}, segments: {}",
        spline.method(),
        spline.segments().len()
    );
    println!("s,x,y,heading,curvature");
    for i in 0..=200 {
        let s = spline.length() * (i as f64 / 200.0);
        let state = spline.sample(s)?;
        println!(
            "{s:.9},{:.9},{:.9},{:.9},{:.9}",
            state.pose.position.x, state.pose.position.y, state.pose.heading, state.curvature
        );
    }
    Ok(())
}
