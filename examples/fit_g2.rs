//! Fit a G² path and print uniformly spaced samples as CSV.
use clothoid::{CurveSample, Pose, fit_g2};

fn main() -> Result<(), clothoid::Error> {
    let start = CurveSample {
        pose: Pose::new(0.0, 0.0, 0.0),
        curvature: 0.0,
    };
    let end = CurveSample {
        pose: Pose::new(4.0, 2.0, 0.8),
        curvature: 0.0,
    };
    let path = fit_g2(start, end)?;

    println!("s,x,y,heading,curvature");
    for i in 0..=60 {
        let s = path.length() * (i as f64 / 60.0);
        let sample = path.sample(s)?;
        println!(
            "{s:.9},{:.9},{:.9},{:.9},{:.9}",
            sample.pose.position.x, sample.pose.position.y, sample.pose.heading, sample.curvature
        );
    }
    Ok(())
}
