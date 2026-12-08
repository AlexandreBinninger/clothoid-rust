//! Dubins curves, the free-heading three-point problem, and polylines.

use clothoid::{Clothoid, Dubins, Dubins3p, Point, PolyLine, Pose};

fn main() -> Result<(), clothoid::Error> {
    let start = Pose::new(0., 0., 0.4);
    let end = Pose::new(3., 0.5, -0.7);
    let kmax = 1.;
    let path = Dubins::fit(start, end, kmax)?;
    println!(
        "Dubins {:?}: length {}",
        path.solution_type(),
        path.length()
    );

    let via = Dubins3p::fit(start, Point::new(1., 1.), end, kmax)?;
    println!(
        "Three-point length: {}, middle heading: {}",
        via.length(),
        via.middle_heading()
    );
    let composite = via.as_composite()?;
    let polygon = PolyLine::from_composite(&composite, 0.01)?;
    println!(
        "Approximation: {} vertices, length {}",
        polygon.vertices().len(),
        polygon.length()
    );
    let line = Clothoid::segment(Pose::new(1.5, -1., std::f64::consts::FRAC_PI_2), 3.)?;
    println!(
        "Contacts: {:?}",
        composite.intersections(&clothoid::CompositeCurve::new(
            [line],
            clothoid::Continuity::G1
        )?)?
    );
    Ok(())
}
