//! Sample the original P4–P9 optimized splines through identical waypoints.
use clothoid::{ClothoidSpline, Point, SplineObjective};

fn main() -> Result<(), clothoid::Error> {
    let points = [
        Point::new(0., 0.),
        Point::new(0.4, 0.15),
        Point::new(1.8, 0.8),
        Point::new(2.4, 0.5),
        Point::new(4., -0.2),
        Point::new(5., 0.3),
    ];
    println!("target,objective,s,x,y,heading,curvature");
    for (target, objective) in [
        ("P4", SplineObjective::EndpointCurvatureRate),
        ("P5", SplineObjective::EndpointLength),
        ("P6", SplineObjective::Length),
        ("P7", SplineObjective::BendingEnergy),
        ("P8", SplineObjective::CurvatureRateEnergy),
        ("P9", SplineObjective::JerkEnergy),
    ] {
        let spline = ClothoidSpline::interpolate_optimized(&points, objective)?;
        let value = spline.objective_value(objective)?;
        for i in 0..=100 {
            let s = spline.length() * (i as f64 / 100.);
            let sample = spline.sample(s)?;
            println!(
                "{target},{value:.12e},{s:.9},{:.9},{:.9},{:.9},{:.9}",
                sample.pose.position.x,
                sample.pose.position.y,
                sample.pose.heading,
                sample.curvature
            );
        }
    }
    Ok(())
}
