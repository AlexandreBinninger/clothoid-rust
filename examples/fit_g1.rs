//! Fit a clothoid and print evenly spaced samples as CSV.

use clothoid::{Clothoid, Pose};

fn main() -> Result<(), clothoid::Error> {
    let curve = Clothoid::fit_g1(Pose::new(0.0, 0.0, 0.0), Pose::new(4.0, 2.0, 0.8))?;

    println!("s,x,y,heading,curvature");
    for i in 0..=20 {
        let s = curve.length() * (i as f64 / 20.0);
        let sample = curve.sample(s)?;
        println!(
            "{s:.9},{:.9},{:.9},{:.9},{:.9}",
            sample.pose.position.x, sample.pose.position.y, sample.pose.heading, sample.curvature
        );
    }
    Ok(())
}
