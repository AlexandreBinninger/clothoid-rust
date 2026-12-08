//! Three variational objectives for open and periodic G¹ biarc splines.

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
    let loop_points = [
        Point::new(0., 0.),
        Point::new(2., -0.4),
        Point::new(3., 0.9),
        Point::new(2.6, 2.1),
        Point::new(0.4, 2.7),
        Point::new(-0.7, 1.0),
    ];
    for objective in [
        BiarcObjective::Length,
        BiarcObjective::AbsoluteCurvature,
        BiarcObjective::BendingEnergy,
    ] {
        let spline = BiarcSpline::interpolate_periodic(&loop_points, objective)?;
        if reference {
            for (&s, point) in spline
                .waypoint_parameters()
                .iter()
                .zip(loop_points.iter().chain(loop_points.first()))
            {
                let p = spline.sample(s)?.pose;
                println!(
                    "Periodic{:?},{:.17e},{:.17e},{:.17e}",
                    objective, point.x, point.y, p.heading
                );
            }
        } else {
            println!(
                "Periodic {objective:?}: {:.9}, length {:.9}",
                spline.objective_value(objective),
                spline.length()
            );
        }
    }
    Ok(())
}
