//! Compare two upstream G² Hermite constructions on identical endpoint states.
use clothoid::{CurveSample, Pose, fit_g2_clc, fit_g2_two_arc};

fn main() -> Result<(), clothoid::Error> {
    let start = CurveSample {
        pose: Pose::new(0., 0., -0.4),
        curvature: 1.3,
    };
    let end = CurveSample {
        pose: Pose::new(3.308741647, 1.962437855, 1.445),
        curvature: 1.1,
    };
    println!("method,s,x,y,heading,curvature");
    for (method, curve) in [
        ("two_arc", fit_g2_two_arc(start, end)?),
        ("clc", fit_g2_clc(start, end)?),
    ] {
        for i in 0..=60 {
            let s = curve.length() * (i as f64 / 60.);
            let sample = curve.sample(s)?;
            println!(
                "{method},{s:.9},{:.9},{:.9},{:.9},{:.9}",
                sample.pose.position.x,
                sample.pose.position.y,
                sample.pose.heading,
                sample.curvature
            );
        }
    }
    Ok(())
}
