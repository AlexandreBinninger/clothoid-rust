//! Three variational objectives for G¹ biarc splines.

use clothoid::{BiarcObjective, BiarcSpline, Point};

fn main() -> Result<(), clothoid::Error> {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.3),
        Point::new(2., 1.2),
        Point::new(3., 0.2),
        Point::new(4.5, 0.5),
    ];
    let initial = BiarcSpline::interpolate(&points)?;
    let reference = std::env::args().any(|arg| arg == "--reference");
    for objective in [
        BiarcObjective::Length,
        BiarcObjective::AbsoluteCurvature,
        BiarcObjective::BendingEnergy,
    ] {
        let spline = BiarcSpline::interpolate_optimized(&points, objective)?;
        if reference {
            // Reproducible inputs for the pinned C++ geometry adapter.
            for (&s, point) in spline.waypoint_parameters().iter().zip(points) {
                let p = spline.sample(s)?.pose;
                println!(
                    "{:?},{:.17e},{:.17e},{:.17e}",
                    objective, point.x, point.y, p.heading
                );
            }
        } else {
            println!(
                "{objective:?}: {:.9} → {:.9}, length {:.9}",
                initial.objective_value(objective),
                spline.objective_value(objective),
                spline.length()
            );
        }
    }
    Ok(())
}
