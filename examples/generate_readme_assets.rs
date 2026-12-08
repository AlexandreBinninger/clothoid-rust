//! Regenerate the README and technical documentation vector illustrations.
//! Run from the repository root: cargo run --example generate_readme_assets

use clothoid::{
    ArcLengthCurve, BiarcObjective, BiarcSpline, BoundingBox, Clothoid, ClothoidSpline,
    CompositeCurve, CurveSample, Dubins, Dubins3p, Point, PolyLine, Pose, SplineObjective, fit_g2,
    fit_g2_clc, fit_g2_fixed_lengths, fit_g2_two_arc,
};
use std::{f64::consts::PI, fmt::Write, fs};

const ORANGE: &str = "#ff8c4b";
const TEAL: &str = "#45d6c4";
const INK: &str = "#eef4f3";
const MUTED: &str = "#aac5c5";
const GRID: &str = "#2b464d";
const BG: &str = "#132a31";

fn sample(curve: &impl ArcLengthCurve, n: usize) -> Vec<Point> {
    (0..=n)
        .map(|i| {
            curve
                .position_at(curve.length() * (i as f64 / n as f64))
                .unwrap()
        })
        .collect()
}

fn path(points: &[Point], map: impl Fn(Point) -> Point) -> String {
    let mut result = String::new();
    for (i, &p) in points.iter().enumerate() {
        let q = map(p);
        let command = if i == 0 { 'M' } else { 'L' };
        write!(result, "{command}{:.3},{:.3} ", q.x, q.y).unwrap();
    }
    result
}

fn svg_header(width: u32, height: u32, title: &str, description: &str) -> String {
    format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" xmlns:serif="http://www.serif.com/" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-labelledby="title desc">
<title id="title">{title}</title>
<desc id="desc">{description}</desc>
"#
    )
}

fn line(out: &mut String, a: Point, b: Point, stroke: &str, width: f64, dash: &str) {
    write!(
        out,
        r#"<line x1="{:.3}" y1="{:.3}" x2="{:.3}" y2="{:.3}" stroke="{stroke}" stroke-width="{width}" stroke-linecap="round" {dash}/>"#,
        a.x, a.y, b.x, b.y
    )
    .unwrap();
}

fn dot(out: &mut String, p: Point, r: f64, fill: &str, stroke: &str) {
    write!(
        out,
        r#"<circle cx="{:.3}" cy="{:.3}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="2"/>"#,
        p.x, p.y
    )
    .unwrap();
}

fn text(out: &mut String, x: f64, y: f64, value: &str, size: f64, color: &str, extra: &str) {
    write!(
        out,
        r#"<text x="{x}" y="{y}" fill="{color}" font-size="{size}" {extra}>{value}</text>"#
    )
    .unwrap();
}

fn stroke_path(
    out: &mut String,
    points: &[Point],
    map: impl Fn(Point) -> Point,
    color: &str,
    width: f64,
    extra: &str,
) {
    write!(
        out,
        r#"<path d="{}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round" {extra}/>"#,
        path(points, map)
    )
    .unwrap();
}

fn logo() -> String {
    let curve = Clothoid::new(Pose::default(), 0., PI, 2.55).unwrap();
    let points = sample(&curve, 350);
    let mut out = svg_header(
        520,
        266,
        "Clothoid Rust — Ferris holding an Euler spiral",
        "The orange Ferris mascot holds the teal mathematical Euler spiral like a curling ribbon.",
    );
    let map = |p: Point| Point::new(232. - 172. * p.x, 139. - 172. * p.y);
    stroke_path(&mut out, &points, map, "#087e83", 11., "");
    stroke_path(&mut out, &points, map, "#39c1b0", 6.5, "");
    // Ferris, flat gesture variant by Karen Rustad Tölva, CC0.
    // Embed only the original SVG shapes, without the original outer viewport.
    let ferris = include_str!("../docs/assets/ferris-gesture.svg");
    let svg = ferris.find("<svg").unwrap();
    let start = svg + ferris[svg..].find('>').unwrap() + 1;
    let end = ferris.rfind("</svg>").unwrap();
    out.push_str(r#"<g transform="translate(208 65) scale(0.25)" fill-rule="evenodd" clip-rule="evenodd" stroke-linejoin="round">"#);
    out.push_str(&ferris[start..end]);
    out.push_str("</g></svg>\n");
    out
}

fn euler_diagram() -> String {
    let curve = Clothoid::new(Pose::default(), 0., PI, 2.6).unwrap();
    let positive = sample(&curve, 450);
    let negative: Vec<_> = positive
        .iter()
        .rev()
        .map(|p| Point::new(-p.x, -p.y))
        .collect();
    let mut out = svg_header(
        900,
        408,
        "An Euler spiral and its linear signed curvature",
        "A teal negative-curvature spiral and orange positive-curvature spiral meet at a zero-curvature inflection. The companion graph shows curvature increasing linearly with signed arc length.",
    );
    write!(out, r#"<rect x="0" y="0" width="900" height="408" rx="16" fill="{BG}"/><g font-family="system-ui, -apple-system, BlinkMacSystemFont, sans-serif">"#).unwrap();
    text(
        &mut out,
        30.,
        39.,
        "Euler spiral",
        25.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        30.,
        64.,
        "Curvature changes continuously through zero",
        15.,
        MUTED,
        "",
    );
    text(
        &mut out,
        583.,
        39.,
        "Signed curvature",
        22.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        583.,
        64.,
        "A linear function of arc length",
        15.,
        MUTED,
        "",
    );
    line(
        &mut out,
        Point::new(554., 24.),
        Point::new(554., 384.),
        GRID,
        1.5,
        "",
    );
    let center = Point::new(275., 222.);
    let map = |p: Point| Point::new(center.x + 167. * p.x, center.y - 167. * p.y);
    for x in [-1., -0.5, 0., 0.5, 1.] {
        let a = map(Point::new(x, -0.82));
        let b = map(Point::new(x, 0.82));
        line(
            &mut out,
            a,
            b,
            if x == 0. { "#58737a" } else { GRID },
            1.,
            if x == 0. {
                ""
            } else {
                r#"stroke-dasharray="3 5""#
            },
        );
    }
    for y in [-0.5, 0., 0.5] {
        line(
            &mut out,
            map(Point::new(-1.18, y)),
            map(Point::new(1.18, y)),
            if y == 0. { "#58737a" } else { GRID },
            1.,
            if y == 0. {
                ""
            } else {
                r#"stroke-dasharray="3 5""#
            },
        );
    }
    text(&mut out, 483., 217., "x", 15., MUTED, "");
    text(&mut out, 283., 91., "y", 15., MUTED, "");
    stroke_path(&mut out, &negative, map, TEAL, 5.5, "");
    stroke_path(&mut out, &positive, map, ORANGE, 5.5, "");
    dot(&mut out, center, 5., INK, BG);
    line(
        &mut out,
        Point::new(280., 227.),
        Point::new(330., 273.),
        MUTED,
        1.1,
        r#"stroke-dasharray="4 4""#,
    );
    text(
        &mut out,
        335.,
        274.,
        "s = 0",
        16.,
        INK,
        r#"font-weight="600""#,
    );
    text(&mut out, 335., 293., "inflection", 14., MUTED, "");
    let gx = 732.;
    let gy = 222.;
    let gs = 46.;
    let gk = 13.5;
    for x in [-2.6, 0., 2.6] {
        line(
            &mut out,
            Point::new(gx + x * gs, 98.),
            Point::new(gx + x * gs, 337.),
            if x == 0. { "#58737a" } else { GRID },
            1.2,
            r#"stroke-dasharray="3 5""#,
        );
    }
    for y in [-PI * 2.6, 0., PI * 2.6] {
        line(
            &mut out,
            Point::new(603., gy - y * gk),
            Point::new(863., gy - y * gk),
            if y == 0. { "#58737a" } else { GRID },
            1.2,
            r#"stroke-dasharray="3 5""#,
        );
    }
    let prev = Point::new(gx - 2.6 * gs, gy + PI * 2.6 * gk);
    let next = Point::new(gx + 2.6 * gs, gy - PI * 2.6 * gk);
    line(&mut out, prev, Point::new(gx, gy), TEAL, 5., "");
    line(&mut out, Point::new(gx, gy), next, ORANGE, 5., "");
    dot(&mut out, Point::new(gx, gy), 5., INK, BG);
    text(&mut out, 742., 93., "κ", 16., MUTED, "");
    text(&mut out, 871., 217., "s", 16., MUTED, "");
    text(&mut out, 603., 365., "−2.6", 14., MUTED, "");
    text(&mut out, gx - 4., 365., "0", 14., MUTED, "");
    text(&mut out, 833., 365., "+2.6", 14., MUTED, "");
    text(
        &mut out,
        626.,
        132.,
        "κ(s) = πs",
        16.,
        INK,
        r#"font-weight="600""#,
    );
    line(
        &mut out,
        Point::new(35., 378.),
        Point::new(63., 378.),
        TEAL,
        5.,
        "",
    );
    text(&mut out, 75., 383., "κ &lt; 0", 15., INK, "");
    line(
        &mut out,
        Point::new(172., 378.),
        Point::new(200., 378.),
        ORANGE,
        5.,
        "",
    );
    text(&mut out, 212., 383., "κ &gt; 0", 15., INK, "");
    dot(&mut out, Point::new(342., 378.), 4., INK, BG);
    text(&mut out, 355., 383., "zero curvature", 15., MUTED, "");
    out.push_str("</g></svg>\n");
    out
}

#[derive(Clone, Copy)]
struct Mapping {
    cx: f64,
    cy: f64,
    scale: f64,
    world_x: f64,
    world_y: f64,
}
impl Mapping {
    fn new(points: &[Point], x: f64, y: f64, width: f64, height: f64) -> Self {
        let min_x = points.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
        let min_y = points.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
        let max_x = points.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max);
        let max_y = points.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max);
        let scale = (width / (max_x - min_x).max(0.01)).min(height / (max_y - min_y).max(0.01));
        Self {
            cx: x + width / 2.,
            cy: y + height / 2.,
            scale,
            world_x: (min_x + max_x) / 2.,
            world_y: (min_y + max_y) / 2.,
        }
    }
    fn map(self, p: Point) -> Point {
        Point::new(
            self.cx + self.scale * (p.x - self.world_x),
            self.cy - self.scale * (p.y - self.world_y),
        )
    }
}

fn showcase() -> String {
    let mut out = svg_header(
        900,
        266,
        "Examples of Clothoids in Rust",
        "Three diagrams generated by Rust: G1 Hermite fitting with tangents, a G2 interpolating spline with waypoints, and a curve with its bounding box, parallel offset and projected point.",
    );
    write!(out,r#"<rect width="900" height="266" rx="16" fill="{BG}"/><g font-family="system-ui, -apple-system, BlinkMacSystemFont, sans-serif"><defs><marker id="arrow" markerWidth="7" markerHeight="7" refX="6" refY="3.5" orient="auto"><path d="M0,0 L7,3.5 L0,7" fill="{MUTED}"/></marker></defs>"#).unwrap();
    for (x, title, sub) in [
        (18., "G¹ fitting", "Match endpoint tangents"),
        (312., "G² spline", "Continuous curvature"),
        (606., "Geometric queries", "Bounds · offset · projection"),
    ] {
        write!(out,r#"<rect x="{x}" y="18" width="276" height="230" rx="12" fill="rgb(25,53,61)" stroke="{GRID}"/>"#).unwrap();
        text(
            &mut out,
            x + 16.,
            46.,
            title,
            20.,
            INK,
            r#"font-weight="700""#,
        );
        text(&mut out, x + 16., 69., sub, 14., MUTED, "");
    }
    let start = Pose::new(0., 0., 0.15);
    let end = Pose::new(4., 2., 1.15);
    let g1 = Clothoid::fit_g1(start, end).unwrap();
    let p = sample(&g1, 200);
    let mut range = p.clone();
    let ta = Point::new(
        start.position.x + 0.65 * start.heading.cos(),
        start.position.y + 0.65 * start.heading.sin(),
    );
    let tb = Point::new(
        end.position.x + 0.65 * end.heading.cos(),
        end.position.y + 0.65 * end.heading.sin(),
    );
    range.extend([ta, tb]);
    let m = Mapping::new(&range, 38., 88., 236., 132.);
    stroke_path(&mut out, &p, |q| m.map(q), ORANGE, 4.6, "");
    for (pose, t) in [(start, ta), (end, tb)] {
        line(
            &mut out,
            m.map(pose.position),
            m.map(t),
            MUTED,
            1.6,
            r#"stroke-dasharray="3 3" marker-end="url(#arrow)""#,
        );
        dot(&mut out, m.map(pose.position), 4.5, INK, BG);
    }

    let waypoints = [
        Point::new(0., 0.),
        Point::new(1., 0.6),
        Point::new(2.5, 1.2),
        Point::new(4., 0.2),
        Point::new(5., 0.8),
    ];
    let spline = ClothoidSpline::interpolate(&waypoints).unwrap();
    let p = sample(&spline, 300);
    let m = Mapping::new(&p, 334., 91., 232., 130.);
    stroke_path(&mut out, &p, |q| m.map(q), TEAL, 4.6, "");
    for point in waypoints {
        dot(&mut out, m.map(point), 4.4, INK, BG);
    }

    let c = Clothoid::new(Pose::new(0., 0., 0.12), -0.15, 0.18, 4.2).unwrap();
    let p = sample(&c, 220);
    let offset = c.offset(0.35).unwrap();
    let po = sample(&offset, 220);
    let query = c.offset_position_at(2.0, -0.7).unwrap();
    let projected = c.project(query).unwrap().point;
    let bounds = c.bounding_box().unwrap();
    let mut range = p.clone();
    range.extend(po.iter().copied());
    range.extend([query, projected, bounds.min(), bounds.max()]);
    let m = Mapping::new(&range, 626., 88., 236., 132.);
    let b0 = m.map(Point::new(bounds.min().x, bounds.max().y));
    let b1 = m.map(Point::new(bounds.max().x, bounds.min().y));
    write!(out,r#"<rect x="{:.3}" y="{:.3}" width="{:.3}" height="{:.3}" rx="2" fill="none" stroke="{MUTED}" stroke-width="1.3" stroke-dasharray="4 4"/>"#, b0.x,b0.y,b1.x-b0.x,b1.y-b0.y).unwrap();
    stroke_path(
        &mut out,
        &po,
        |q| m.map(q),
        TEAL,
        3.,
        r#"stroke-dasharray="7 5""#,
    );
    stroke_path(&mut out, &p, |q| m.map(q), ORANGE, 4.5, "");
    line(
        &mut out,
        m.map(query),
        m.map(projected),
        INK,
        1.7,
        r#"stroke-dasharray="3 4""#,
    );
    dot(&mut out, m.map(projected), 4., INK, BG);
    dot(&mut out, m.map(query), 4., BG, INK);
    out.push_str("</g></svg>\n");
    out
}

fn figure(width: u32, height: u32, title: &str, desc: &str) -> String {
    let mut out = svg_header(width, height, title, desc);
    write!(out,r#"<rect width="{width}" height="{height}" rx="16" fill="{BG}"/><g font-family="system-ui, -apple-system, BlinkMacSystemFont, sans-serif">"#).unwrap();
    out
}

fn finish(mut out: String) -> String {
    out.push_str("</g></svg>\n");
    out
}

fn fresnel_regimes() -> String {
    let mut out = figure(
        900,
        278,
        "Three numerical regimes",
        "Cosine integrands for a small phase, a moderate phase and an oscillatory quadratic phase. The last curve slows its oscillation at a stationary point.",
    );
    for (i, title, subtitle, q, b, color) in [
        (0, "Small phase", "Taylor expansion", 2e-5, 4e-5, TEAL),
        (
            1,
            "Moderate phase",
            "Gauss–Legendre quadrature",
            5.,
            3.,
            ORANGE,
        ),
        (
            2,
            "Oscillatory phase",
            "Endpoint + stationary contributions",
            200.,
            -200.,
            TEAL,
        ),
    ] {
        let x = 20. + i as f64 * 294.;
        write!(out,r#"<rect x="{x}" y="18" width="272" height="242" rx="12" fill="rgb(25,53,61)" stroke="{GRID}"/>"#).unwrap();
        text(
            &mut out,
            x + 15.,
            47.,
            title,
            20.,
            INK,
            r#"font-weight="700""#,
        );
        text(&mut out, x + 15., 69., subtitle, 13., MUTED, "");
        let map = |p: Point| Point::new(x + 25. + 222. * p.x, 153. - 51. * p.y);
        for y in [-1., 0., 1.] {
            line(
                &mut out,
                map(Point::new(0., y)),
                map(Point::new(1., y)),
                GRID,
                1.,
                r#"stroke-dasharray="4 5""#,
            );
        }
        if i == 2 {
            let sx = map(Point::new(0.5, 0.)).x;
            line(
                &mut out,
                Point::new(sx, 90.),
                Point::new(sx, 211.),
                MUTED,
                1.2,
                r#"stroke-dasharray="4 4""#,
            );
            text(
                &mut out,
                sx,
                226.,
                "t* = ½",
                13.,
                INK,
                r#"text-anchor="middle""#,
            );
        }
        let points: Vec<_> = (0..=900)
            .map(|j| {
                let t = j as f64 / 900.;
                Point::new(t, (q * t * t + b * t).cos())
            })
            .collect();
        stroke_path(&mut out, &points, map, color, 2.7, "");
        text(&mut out, x + 21., 226., "0", 13., MUTED, "");
        text(&mut out, x + 244., 226., "1", 13., MUTED, "");
        text(&mut out, x + 252., 210., "t", 13., MUTED, "");
        let note = match i {
            0 => "Almost constant integrand",
            1 => "Bounded phase change",
            _ => "Oscillations slow near t*",
        };
        text(&mut out, x + 15., 247., note, 13., MUTED, "");
    }
    finish(out)
}

fn state_path(curve: &impl ArcLengthCurve, n: usize) -> Vec<Point> {
    (0..=n)
        .map(|i| {
            let t = i as f64 / n as f64;
            Point::new(t, curve.curvature_at(t * curve.length()).unwrap())
        })
        .collect()
}

fn hermite_fitting() -> String {
    let start = Pose::new(0., 0., 0.);
    let end = Pose::new(4., 2., 0.8);
    let g1 = Clothoid::fit_g1(start, end).unwrap();
    let g2 = fit_g2(
        CurveSample {
            pose: start,
            curvature: 0.,
        },
        CurveSample {
            pose: end,
            curvature: 0.,
        },
    )
    .unwrap();
    let p1 = sample(&g1, 250);
    let p2 = sample(&g2, 250);
    let mut range = p1.clone();
    range.extend(p2.iter().copied());
    let mut out = figure(
        900,
        430,
        "G1 and G2 Hermite interpolation",
        "Two curves with identical endpoint poses. A single clothoid has a linear curvature profile; three clothoids achieve specified zero endpoint curvatures with continuous piecewise-linear curvature.",
    );
    let k1 = state_path(&g1, 150);
    let k2 = state_path(&g2, 180);
    let ymin = k1.iter().chain(&k2).map(|p| p.y).fold(0.0_f64, f64::min);
    let ymax = k1.iter().chain(&k2).map(|p| p.y).fold(0.0_f64, f64::max);
    let kmax = (ymax - ymin).max(0.01);
    for (x, title, sub) in [
        (22., "G¹ — one clothoid", "Position + tangent"),
        (
            462.,
            "G² — three clothoids",
            "Position + tangent + curvature",
        ),
    ] {
        write!(out,r#"<rect x="{x}" y="18" width="416" height="394" rx="12" fill="rgb(25,53,61)" stroke="{GRID}"/>"#).unwrap();
        text(
            &mut out,
            x + 16.,
            47.,
            title,
            22.,
            INK,
            r#"font-weight="700""#,
        );
        text(&mut out, x + 16., 71., sub, 14., MUTED, "");
        let m = Mapping::new(&range, x + 35., 86., 346., 146.);
        let is_g2 = x > 100.;
        if is_g2 {
            for (j, arc) in g2.segments().iter().enumerate() {
                let points = sample(arc, 120);
                stroke_path(
                    &mut out,
                    &points,
                    |p| m.map(p),
                    if j == 1 { ORANGE } else { TEAL },
                    4.7,
                    "",
                );
                if j < 2 {
                    dot(
                        &mut out,
                        m.map(arc.end().unwrap().pose.position),
                        4.,
                        INK,
                        BG,
                    );
                }
            }
        } else {
            stroke_path(&mut out, &p1, |p| m.map(p), ORANGE, 4.7, "");
        }
        for p in [start.position, end.position] {
            dot(&mut out, m.map(p), 5., INK, BG);
        }
        text(
            &mut out,
            x + 16.,
            263.,
            "Curvature κ",
            15.,
            INK,
            r#"font-weight="600""#,
        );
        let map = |p: Point| Point::new(x + 35. + 346. * p.x, 375. - 88. * (p.y - ymin) / kmax);
        let zero = map(Point::new(0., 0.)).y;
        line(
            &mut out,
            Point::new(x + 35., zero),
            Point::new(x + 381., zero),
            MUTED,
            1.,
            r#"stroke-dasharray="4 5""#,
        );
        text(&mut out, x + 18., zero + 5., "0", 12., MUTED, "");
        if is_g2 {
            let mut begin = 0.;
            for (j, (arc, end_s)) in g2.segments().iter().zip(g2.segment_ends()).enumerate() {
                let left = Point::new(begin / g2.length(), arc.initial_curvature());
                let right =
                    Point::new(end_s / g2.length(), arc.curvature_at(arc.length()).unwrap());
                line(
                    &mut out,
                    map(left),
                    map(right),
                    if j == 1 { ORANGE } else { TEAL },
                    3.8,
                    "",
                );
                if j < 2 {
                    let p = map(right);
                    line(
                        &mut out,
                        Point::new(p.x, 280.),
                        Point::new(p.x, 381.),
                        GRID,
                        1.,
                        r#"stroke-dasharray="4 3""#,
                    );
                    dot(&mut out, p, 4., INK, BG);
                }
                begin = end_s;
            }
            for p in [Point::new(0., 0.), Point::new(1., 0.)] {
                dot(&mut out, map(p), 4.5, INK, BG);
            }
        } else {
            stroke_path(&mut out, &k1, map, ORANGE, 3.8, "");
        }
        text(&mut out, x + 35., 396., "0", 12., MUTED, "");
        text(
            &mut out,
            x + 381.,
            396.,
            "1",
            12.,
            MUTED,
            r#"text-anchor="end""#,
        );
        text(
            &mut out,
            x + 208.,
            396.,
            "s / L",
            14.,
            MUTED,
            r#"text-anchor="middle""#,
        );
    }
    finish(out)
}

fn g2_alternatives() -> String {
    // Construct endpoint states admitting both families, then fit them
    // with the public solvers rather than drawing idealized curves.
    let first = Clothoid::new(Pose::new(0., 0., -0.4), 1.3, -1.3 / 1.4, 1.4).unwrap();
    let middle = Clothoid::segment(first.end().unwrap().pose, 1.).unwrap();
    let last = Clothoid::new(middle.end().unwrap().pose, 0., 1.1 / 1.7, 1.7).unwrap();
    let start = first.sample(0.).unwrap();
    let end = last.end().unwrap();
    let two = fit_g2_two_arc(start, end).unwrap();
    let clc = fit_g2_clc(start, end).unwrap();
    g2_profile_pair(
        "Two-arc and clothoid-line-clothoid G2 fitting",
        "Identical endpoint positions, tangents and curvatures. The two-arc curve has one curvature knot; clothoid-line-clothoid has a straight middle segment with exactly zero curvature.",
        start,
        end,
        [
            ("Two clothoids", "One curvature-continuous join", &two),
            (
                "Clothoid–line–clothoid",
                "Zero curvature along the middle",
                &clc,
            ),
        ],
    )
}

fn g2_fixed_lengths() -> String {
    let start = CurveSample {
        pose: Pose::default(),
        curvature: 0.,
    };
    let end = CurveSample {
        pose: Pose::new(4., 2., 0.8),
        curvature: 0.,
    };
    let automatic = fit_g2(start, end).unwrap().as_composite().unwrap();
    let fixed = fit_g2_fixed_lengths(start, end, 0.8, 2.0)
        .unwrap()
        .as_composite()
        .unwrap();
    let automatic_label = format!(
        "Outer lengths: {:.2} / {:.2}",
        automatic.segments()[0].length(),
        automatic.segments()[2].length()
    );
    g2_profile_pair(
        "Automatic and fixed outer-length G2 fitting",
        "Both paths share their endpoint states. The automatic solver chooses outer lengths, and the fixed solver uses prescribed lengths of 0.8 and 2.0, changing the middle length and join curvatures.",
        start,
        end,
        [
            ("Automatic outer lengths", &automatic_label, &automatic),
            ("Fixed outer lengths", "Prescribed: 0.80 / 2.00", &fixed),
        ],
    )
}

fn g2_profile_pair(
    title: &str,
    description: &str,
    start: CurveSample,
    end: CurveSample,
    panels: [(&str, &str, &CompositeCurve); 2],
) -> String {
    let mut range = sample(panels[0].2, 220);
    range.extend(sample(panels[1].2, 220));
    let mut out = figure(900, 412, title, description);
    let (mut ymin, mut ymax) = (0.0_f64, 0.0_f64);
    for (_, _, curve) in panels {
        for arc in curve.segments() {
            for k in [arc.initial_curvature(), arc.end().unwrap().curvature] {
                ymin = ymin.min(k);
                ymax = ymax.max(k);
            }
        }
    }
    ymin -= 0.06;
    ymax += 0.06;
    for (i, (title, subtitle, curve)) in panels.into_iter().enumerate() {
        let x = 22. + 440. * i as f64;
        write!(out,r#"<rect x="{x}" y="18" width="416" height="376" rx="12" fill="rgb(25,53,61)" stroke="{GRID}"/>"#).unwrap();
        text(
            &mut out,
            x + 16.,
            47.,
            title,
            22.,
            INK,
            r#"font-weight="700""#,
        );
        text(&mut out, x + 16., 71., subtitle, 14., MUTED, "");
        let m = Mapping::new(&range, x + 35., 87., 346., 123.);
        let map = |p: Point| {
            Point::new(
                x + 35. + 346. * p.x,
                350. - 106. * (p.y - ymin) / (ymax - ymin),
            )
        };
        let zero = map(Point::default()).y;
        line(
            &mut out,
            Point::new(x + 35., zero),
            Point::new(x + 381., zero),
            MUTED,
            1.,
            r#"stroke-dasharray="4 5""#,
        );
        text(&mut out, x + 18., zero + 5., "0", 12., MUTED, "");
        text(
            &mut out,
            x + 16.,
            229.,
            "Curvature κ",
            15.,
            INK,
            r#"font-weight="600""#,
        );
        let mut begin = 0.;
        for (j, (arc, &end_s)) in curve
            .segments()
            .iter()
            .zip(curve.segment_ends())
            .enumerate()
        {
            let color = if j == 1 { ORANGE } else { TEAL };
            stroke_path(&mut out, &sample(arc, 160), |p| m.map(p), color, 5., "");
            let a = map(Point::new(begin / curve.length(), arc.initial_curvature()));
            let b = map(Point::new(
                end_s / curve.length(),
                arc.end().unwrap().curvature,
            ));
            line(&mut out, a, b, color, 3.8, "");
            if j + 1 < curve.segments().len() {
                dot(
                    &mut out,
                    m.map(arc.end().unwrap().pose.position),
                    4.,
                    INK,
                    BG,
                );
                dot(&mut out, b, 4., INK, BG);
            }
            begin = end_s;
        }
        for p in [start.pose.position, end.pose.position] {
            dot(&mut out, m.map(p), 5., INK, BG);
        }
        for p in [
            Point::new(0., start.curvature),
            Point::new(1., end.curvature),
        ] {
            dot(&mut out, map(p), 4.5, INK, BG);
        }
        text(&mut out, x + 35., 375., "0", 12., MUTED, "");
        text(
            &mut out,
            x + 381.,
            375.,
            "1",
            12.,
            MUTED,
            r#"text-anchor="end""#,
        );
        text(
            &mut out,
            x + 208.,
            375.,
            "s / L",
            14.,
            MUTED,
            r#"text-anchor="middle""#,
        );
    }
    finish(out)
}

fn spline_curvature() -> String {
    let waypoints = [
        Point::new(0., 0.),
        Point::new(0.8, 0.4),
        Point::new(2., 1.35),
        Point::new(3.4, 0.7),
        Point::new(4.5, -0.15),
        Point::new(6., 0.5),
    ];
    let spline = ClothoidSpline::interpolate(&waypoints).unwrap();
    let points = sample(&spline, 320);
    let mut out = figure(
        900,
        412,
        "A curvature-continuous natural spline",
        "Six waypoints connected by five clothoids, with a piecewise-linear curvature graph whose values coincide at each join and are zero at both endpoints.",
    );
    text(
        &mut out,
        28.,
        39.,
        "One clothoid per waypoint interval",
        24.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        28.,
        63.,
        "A natural spline: curvature is zero at both ends",
        15.,
        MUTED,
        "",
    );
    let m = Mapping::new(&points, 45., 76., 810., 148.);
    for (i, segment) in spline.segments().iter().enumerate() {
        let p = sample(segment, 100);
        stroke_path(
            &mut out,
            &p,
            |p| m.map(p),
            if i % 2 == 0 { TEAL } else { ORANGE },
            4.7,
            "",
        );
    }
    for (i, p) in waypoints.into_iter().enumerate() {
        let q = m.map(p);
        dot(&mut out, q, 5., INK, BG);
        let label = match i {
            0 => "P₀",
            1 => "P₁",
            2 => "P₂",
            3 => "P₃",
            4 => "P₄",
            _ => "P₅",
        };
        text(
            &mut out,
            q.x,
            q.y - 12.,
            label,
            15.,
            INK,
            r#"text-anchor="middle" font-weight="600""#,
        );
    }
    line(
        &mut out,
        Point::new(28., 235.),
        Point::new(872., 235.),
        GRID,
        1.2,
        "",
    );
    text(
        &mut out,
        28.,
        261.,
        "Signed curvature κ(s)",
        17.,
        INK,
        r#"font-weight="600""#,
    );
    let profile = state_path(&spline, 320);
    let lo = profile.iter().map(|p| p.y).fold(0.0_f64, f64::min);
    let hi = profile.iter().map(|p| p.y).fold(0.0_f64, f64::max);
    let map = |p: Point| {
        Point::new(
            55. + 790. * p.x,
            379. - 98. * (p.y - lo) / (hi - lo).max(0.01),
        )
    };
    let zero = map(Point::new(0., 0.)).y;
    line(
        &mut out,
        Point::new(55., zero),
        Point::new(845., zero),
        MUTED,
        1.,
        r#"stroke-dasharray="4 4""#,
    );
    text(&mut out, 31., zero + 4., "0", 13., MUTED, "");
    let mut begin = 0.;
    for (i, (seg, &end_s)) in spline
        .segments()
        .iter()
        .zip(spline.as_composite().segment_ends())
        .enumerate()
    {
        let a = map(Point::new(begin / spline.length(), seg.initial_curvature()));
        let b = map(Point::new(
            end_s / spline.length(),
            seg.curvature_at(seg.length()).unwrap(),
        ));
        line(
            &mut out,
            Point::new(a.x, 273.),
            Point::new(a.x, 384.),
            GRID,
            1.,
            r#"stroke-dasharray="3 5""#,
        );
        line(
            &mut out,
            a,
            b,
            if i % 2 == 0 { TEAL } else { ORANGE },
            4.2,
            "",
        );
        dot(&mut out, a, 4., INK, BG);
        dot(&mut out, b, 4., INK, BG);
        begin = end_s;
    }
    text(&mut out, 55., 400., "0", 13., MUTED, "");
    text(
        &mut out,
        450.,
        400.,
        "arc length s",
        14.,
        MUTED,
        r#"text-anchor="middle""#,
    );
    text(
        &mut out,
        845.,
        400.,
        "L",
        13.,
        MUTED,
        r#"text-anchor="end""#,
    );
    finish(out)
}

fn spline_optimization() -> String {
    let points = [
        Point::new(0., 0.),
        Point::new(0.4, 0.15),
        Point::new(1.8, 0.8),
        Point::new(2.4, 0.5),
        Point::new(4., -0.2),
        Point::new(5., 0.3),
    ];
    let choices = [
        ("P6 · Length", TEAL, SplineObjective::Length),
        (
            "P7 · Bending energy",
            ORANGE,
            SplineObjective::BendingEnergy,
        ),
        (
            "P8 · Curvature rate",
            "#efd283",
            SplineObjective::CurvatureRateEnergy,
        ),
    ];
    let curves = choices.map(|(_, _, objective)| {
        ClothoidSpline::interpolate_optimized(&points, objective).unwrap()
    });
    let paths = curves.each_ref().map(|c| sample(c, 320));
    let range: Vec<_> = paths.iter().flatten().copied().collect();
    let profiles = curves.each_ref().map(|c| {
        let mut p = vec![Point::new(0., c.start().curvature)];
        for (arc, &s) in c.segments().iter().zip(c.as_composite().segment_ends()) {
            p.push(Point::new(s / c.length(), arc.end().unwrap().curvature));
        }
        p
    });
    let mut out = figure(
        900,
        432,
        "Variational G2 spline objectives",
        "Three curvature-continuous splines through the same six waypoints, minimizing total length, bending energy or curvature-rate energy. Their curvature profiles expose the different tradeoffs.",
    );
    text(
        &mut out,
        28.,
        37.,
        "Same waypoints, different objectives",
        24.,
        INK,
        r#"font-weight="700""#,
    );
    for (i, (label, color, _)) in choices.iter().enumerate() {
        let x = 30. + 280. * i as f64;
        line(
            &mut out,
            Point::new(x, 63.),
            Point::new(x + 22., 63.),
            color,
            4.,
            "",
        );
        text(&mut out, x + 31., 68., label, 15., INK, "");
    }
    let mapping = Mapping::new(&range, 50., 86., 800., 132.);
    for ((_, color, _), path) in choices.iter().zip(&paths) {
        stroke_path(&mut out, path, |p| mapping.map(p), color, 3.4, "");
    }
    for p in points {
        dot(&mut out, mapping.map(p), 5., INK, BG);
    }
    line(
        &mut out,
        Point::new(28., 236.),
        Point::new(872., 236.),
        GRID,
        1.2,
        "",
    );
    text(
        &mut out,
        28.,
        262.,
        "Signed curvature κ(s)",
        17.,
        INK,
        r#"font-weight="600""#,
    );
    let lo = profiles
        .iter()
        .flatten()
        .map(|p| p.y)
        .fold(0.0_f64, f64::min);
    let hi = profiles
        .iter()
        .flatten()
        .map(|p| p.y)
        .fold(0.0_f64, f64::max);
    let map = |p: Point| {
        Point::new(
            55. + 790. * p.x,
            391. - 111. * (p.y - lo) / (hi - lo).max(0.01),
        )
    };
    let zero = map(Point::default()).y;
    line(
        &mut out,
        Point::new(55., zero),
        Point::new(845., zero),
        MUTED,
        1.,
        r#"stroke-dasharray="4 4""#,
    );
    text(&mut out, 33., zero + 4., "0", 13., MUTED, "");
    for ((_, color, _), profile) in choices.iter().zip(&profiles) {
        stroke_path(&mut out, profile, map, color, 3.3, "");
        for &p in profile {
            dot(&mut out, map(p), 3., color, BG);
        }
    }
    text(&mut out, 55., 414., "0", 13., MUTED, "");
    text(
        &mut out,
        845.,
        414.,
        "1",
        13.,
        MUTED,
        r#"text-anchor="end""#,
    );
    text(
        &mut out,
        450.,
        414.,
        "s / L",
        14.,
        MUTED,
        r#"text-anchor="middle""#,
    );
    finish(out)
}

fn biarc_optimization() -> String {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.3),
        Point::new(2., 1.2),
        Point::new(3., 0.2),
        Point::new(4.5, 0.5),
    ];
    let choices = [
        ("P1 · Minimum length", TEAL, BiarcObjective::Length),
        (
            "P2 · Minimum turning",
            "#efd283",
            BiarcObjective::AbsoluteCurvature,
        ),
        ("P3 · Bending energy", ORANGE, BiarcObjective::BendingEnergy),
    ];
    let curves = choices
        .map(|(_, _, objective)| BiarcSpline::interpolate_optimized(&points, objective).unwrap());
    let paths = curves.each_ref().map(|c| sample(c, 280));
    let range: Vec<_> = paths.iter().flatten().copied().collect();
    let kmax = curves
        .iter()
        .flat_map(|c| c.as_composite().segments())
        .map(|c| c.initial_curvature().abs())
        .fold(0.1, f64::max);
    let mut out = figure(
        900,
        340,
        "Variational biarc splines",
        "Three G1 biarc splines pass through identical points using the objectives from Bertolazzi, Frego and Biral. Each has a piecewise-constant curvature; the mid-arc joins are marked by small dots.",
    );
    text(
        &mut out,
        28.,
        35.,
        "Optimizing the tangent directions of a biarc spline",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    for (i, (((label, color, objective), curve), path)) in
        choices.iter().zip(&curves).zip(&paths).enumerate()
    {
        let x = 26. + 290. * i as f64;
        text(&mut out, x, 67., label, 16., color, r#"font-weight="600""#);
        let mapping = Mapping::new(&range, x + 7., 84., 256., 114.);
        stroke_path(&mut out, path, |p| mapping.map(p), color, 3.4, "");
        for p in points {
            dot(&mut out, mapping.map(p), 4., INK, BG);
        }
        for &s in curve.as_composite().segment_ends().iter().step_by(2) {
            dot(
                &mut out,
                mapping.map(curve.sample(s).unwrap().pose.position),
                2.8,
                color,
                BG,
            );
        }
        let x0 = x + 8.;
        let y0 = 254.;
        line(
            &mut out,
            Point::new(x0, y0),
            Point::new(x0 + 254., y0),
            GRID,
            1.,
            "",
        );
        let mut step_path = Vec::new();
        let mut start = 0.;
        for (arc, &end) in curve
            .as_composite()
            .segments()
            .iter()
            .zip(curve.as_composite().segment_ends())
        {
            let y = y0 - 36. * arc.initial_curvature() / kmax;
            step_path.push(Point::new(x0 + 254. * start / curve.length(), y));
            step_path.push(Point::new(x0 + 254. * end / curve.length(), y));
            start = end;
        }
        stroke_path(&mut out, &step_path, |p| p, color, 2.4, "");
        text(&mut out, x0, 207., "κ(s), common scale", 11., MUTED, "");
        text(
            &mut out,
            x0,
            309.,
            &format!("Objective = {:.3}", curve.objective_value(*objective)),
            13.,
            INK,
            "",
        );
    }
    finish(out)
}

fn biarc_periodic() -> String {
    let points = [
        Point::new(0., 0.),
        Point::new(2., -0.4),
        Point::new(3., 0.9),
        Point::new(2.6, 2.1),
        Point::new(0.4, 2.7),
        Point::new(-0.7, 1.0),
    ];
    let spline = BiarcSpline::interpolate_periodic(&points, BiarcObjective::BendingEnergy).unwrap();
    let path = sample(&spline, 400);
    let mapping = Mapping::new(&path, 70., 78., 384., 234.);
    let mut out = figure(
        900,
        354,
        "Periodic biarc spline",
        "A closed biarc spline with a common tangent at the seam. The cyclic Hessian couples adjacent headings, including the first and last.",
    );
    text(
        &mut out,
        28.,
        35.,
        "Periodic biarcs: one shared tangent at the seam",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    text(&mut out, 28., 64., "Closed G¹ geometry", 15., TEAL, "");
    stroke_path(&mut out, &path, |p| mapping.map(p), TEAL, 3.8, "");
    for &p in &points[1..] {
        dot(&mut out, mapping.map(p), 5., INK, BG);
    }
    let seam = spline.sample(0.).unwrap();
    let t = seam.tangent();
    let p = mapping.map(points[0]);
    let tangent = Point::new(t.x, -t.y);
    line(
        &mut out,
        Point::new(p.x - 30. * tangent.x, p.y - 30. * tangent.y),
        Point::new(p.x + 46. * tangent.x, p.y + 46. * tangent.y),
        ORANGE,
        2.4,
        r#"stroke-dasharray="6 4""#,
    );
    dot(&mut out, p, 6., ORANGE, BG);
    text(
        &mut out,
        28.,
        327.,
        "Orange: shared start/end tangent",
        13.,
        MUTED,
        "",
    );
    text(&mut out, 510., 64., "Cyclic Hessian", 15., TEAL, "");
    let (x, y, cell) = (565., 91., 33.);
    for r in 0..6_u32 {
        for c in 0..6_u32 {
            let corner = (r == 0 && c == 5) || (r == 5 && c == 0);
            let fill = if corner {
                ORANGE
            } else if r.abs_diff(c) <= 1 {
                TEAL
            } else {
                GRID
            };
            write!(
                out,
                r#"<rect x="{}" y="{}" width="29" height="29" rx="3" fill="{fill}"/>"#,
                x + cell * c as f64,
                y + cell * r as f64
            )
            .unwrap();
        }
    }
    text(
        &mut out,
        510.,
        309.,
        "Orange: first/last knot coupling",
        13.,
        MUTED,
        "",
    );
    text(
        &mut out,
        510.,
        329.,
        "Linear-time bordered Newton solve",
        13.,
        INK,
        "",
    );
    finish(out)
}

fn additional_constructors() -> String {
    let start = Pose::new(0., 0., 0.2);
    let end = Point::new(2., 1.);
    let forward = Clothoid::fit_forward(start, 0.15, end).unwrap();
    let points = [
        Point::new(0., 0.),
        Point::new(0.2, 0.8),
        Point::new(2.8, 0.6),
    ];
    let circle = Clothoid::fit_circle_three_points(points[0], points[1], points[2]).unwrap();
    let biarc = clothoid::Biarc::fit_three_points(points[0], points[1], points[2]).unwrap();
    let knots = [
        Point::new(0., 0.),
        Point::new(0.6, 0.3),
        Point::new(1.6, 1.),
        Point::new(2.5, 0.4),
        Point::new(3.4, 0.6),
    ];
    let list = CompositeCurve::interpolate_g1(&knots).unwrap();
    let mut out = figure(
        900,
        328,
        "Additional curve constructors",
        "Forward clothoid with prescribed starting curvature, circular and biarc interpolants through three points, and a G1 clothoid list through five waypoints.",
    );
    text(
        &mut out,
        28.,
        35.,
        "From prescribed geometry to fitted curves",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    text(&mut out, 28., 68., "Forward clothoid", 16., INK, "");
    let path = sample(&forward, 240);
    let m = Mapping::new(&path, 34., 93., 244., 158.);
    stroke_path(&mut out, &path, |p| m.map(p), TEAL, 3.8, "");
    let p0 = m.map(start.position);
    let p1 = m.map(end);
    line(
        &mut out,
        p0,
        Point::new(
            p0.x + 37. * start.heading.cos(),
            p0.y - 37. * start.heading.sin(),
        ),
        ORANGE,
        2.,
        r#"stroke-dasharray="5 3""#,
    );
    dot(&mut out, p0, 5., ORANGE, BG);
    dot(&mut out, p1, 5., INK, BG);
    text(
        &mut out,
        28.,
        279.,
        "Start pose + κ₀ = 0.15",
        14.,
        ORANGE,
        "",
    );
    text(&mut out, 28., 303., "Free final tangent", 12., MUTED, "");
    text(&mut out, 322., 68., "Three ordered points", 16., INK, "");
    let a = sample(&circle, 240);
    let b = sample(&biarc, 240);
    let range: Vec<_> = a.iter().chain(&b).copied().collect();
    let m = Mapping::new(&range, 330., 93., 244., 158.);
    stroke_path(
        &mut out,
        &a,
        |p| m.map(p),
        MUTED,
        2.5,
        r#"stroke-dasharray="5 4""#,
    );
    stroke_path(&mut out, &b, |p| m.map(p), ORANGE, 3.5, "");
    for p in points {
        dot(&mut out, m.map(p), 5., INK, BG);
    }
    text(&mut out, 322., 279., "Dashed: circle", 14., MUTED, "");
    text(
        &mut out,
        322.,
        301.,
        "Orange: two circular arcs",
        12.,
        ORANGE,
        "",
    );
    text(&mut out, 616., 68., "G¹ clothoid list", 16., INK, "");
    let path = sample(&list, 320);
    let m = Mapping::new(&path, 624., 93., 244., 158.);
    for (i, seg) in list.segments().iter().enumerate() {
        stroke_path(
            &mut out,
            &sample(seg, 100),
            |p| m.map(p),
            if i % 2 == 0 { TEAL } else { ORANGE },
            3.4,
            "",
        );
    }
    for &p in &knots {
        dot(&mut out, m.map(p), 4.5, INK, BG);
    }
    text(
        &mut out,
        616.,
        279.,
        "One clothoid per interval",
        14.,
        TEAL,
        "",
    );
    text(
        &mut out,
        616.,
        303.,
        "Shared tangent at each knot",
        12.,
        MUTED,
        "",
    );
    finish(out)
}

fn path_families() -> String {
    let start = Pose::new(0., 0., 0.4);
    let end = Pose::new(3., 0.5, -0.7);
    let via = Point::new(1., 1.);
    let dubins = Dubins::fit(start, end, 1.).unwrap();
    let three = Dubins3p::fit(start, via, end, 1.).unwrap();
    let curve = Clothoid::new(Pose::new(0., 0., 0.1), -0.4, 0.3, 5.).unwrap();
    let polygon = PolyLine::from_clothoid(&curve, 0.04).unwrap();
    let mut out = figure(
        900,
        334,
        "Additional upstream path families",
        "A shortest bounded-curvature Dubins curve, a three-point curve with a shared middle tangent, and a clothoid approximated by a piecewise-linear curve.",
    );
    text(
        &mut out,
        28.,
        35.,
        "Three more curve families from Clothoids",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    text(&mut out, 28., 68., "Two-point Dubins", 16., INK, "");
    let path = sample(&dubins, 240);
    let m = Mapping::new(&path, 32., 92., 246., 160.);
    for (arc, color) in dubins.segments().iter().zip([TEAL, ORANGE, "#efd283"]) {
        stroke_path(&mut out, &sample(arc, 100), |p| m.map(p), color, 3.8, "");
    }
    for p in [start.position, end.position] {
        dot(&mut out, m.map(p), 5., INK, BG);
    }
    text(
        &mut out,
        28.,
        286.,
        &format!(
            "{:?} · length {:.3}",
            dubins.solution_type(),
            dubins.length()
        ),
        14.,
        TEAL,
        r#"font-weight="600""#,
    );
    text(
        &mut out,
        28.,
        307.,
        "Circular and straight pieces",
        12.,
        MUTED,
        "",
    );
    text(&mut out, 322., 68., "Three-point Dubins", 16., INK, "");
    let path = sample(&three, 300);
    let m = Mapping::new(&path, 326., 92., 246., 160.);
    for (leg, color) in three.legs().iter().zip([TEAL, ORANGE]) {
        stroke_path(&mut out, &sample(leg, 150), |p| m.map(p), color, 3.8, "");
    }
    for p in [start.position, end.position] {
        dot(&mut out, m.map(p), 5., INK, BG);
    }
    let mid = m.map(via);
    let heading = three.middle_heading();
    let t = Point::new(heading.cos(), -heading.sin());
    line(
        &mut out,
        Point::new(mid.x - 24. * t.x, mid.y - 24. * t.y),
        Point::new(mid.x + 24. * t.x, mid.y + 24. * t.y),
        INK,
        1.5,
        r#"stroke-dasharray="4 4""#,
    );
    dot(&mut out, mid, 6., INK, BG);
    text(
        &mut out,
        322.,
        286.,
        &format!("Length {:.3}", three.length()),
        14.,
        TEAL,
        r#"font-weight="600""#,
    );
    text(
        &mut out,
        322.,
        307.,
        "Free intermediate tangent",
        12.,
        MUTED,
        "",
    );
    text(&mut out, 615., 68., "Polyline approximation", 16., INK, "");
    let path = sample(&curve, 240);
    let m = Mapping::new(&path, 619., 92., 246., 160.);
    stroke_path(
        &mut out,
        &path,
        |p| m.map(p),
        MUTED,
        2.4,
        r#"stroke-dasharray="5 4""#,
    );
    stroke_path(&mut out, polygon.vertices(), |p| m.map(p), ORANGE, 3.2, "");
    for &p in polygon.vertices() {
        dot(&mut out, m.map(p), 3., ORANGE, BG);
    }
    text(
        &mut out,
        615.,
        286.,
        &format!("{} vertices", polygon.vertices().len()),
        14.,
        ORANGE,
        r#"font-weight="600""#,
    );
    text(
        &mut out,
        615.,
        307.,
        "Bounded spatial deviation",
        12.,
        MUTED,
        "",
    );
    finish(out)
}

fn singular_offsets() -> String {
    let base = Clothoid::new(Pose::default(), 0., 1., 2.).unwrap();
    let offset = base.offset_with_cusps(1.).unwrap();
    let base_path = sample(&base, 240);
    let branches: Vec<_> = offset
        .segments()
        .iter()
        .map(|branch| sample(branch, 180))
        .collect();
    let range: Vec<_> = base_path
        .iter()
        .chain(branches.iter().flatten())
        .copied()
        .collect();
    let map = Mapping::new(&range, 34., 91., 300., 202.);
    let mut out = figure(
        900,
        352,
        "Singular ISO offsets",
        "A clothoid parallel split at a cusp, the signed speed changes sign through zero, and a circular arc collapses to its center at the radius offset.",
    );
    text(
        &mut out,
        28.,
        35.,
        "Singular offsets: split, reverse, or collapse",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        28.,
        64.,
        "Clothoid with an interior cusp",
        15.,
        INK,
        "",
    );
    stroke_path(
        &mut out,
        &base_path,
        |p| map.map(p),
        MUTED,
        2.2,
        r#"stroke-dasharray="5 5""#,
    );
    for (path, color) in branches.iter().zip([TEAL, ORANGE]) {
        stroke_path(&mut out, path, |p| map.map(p), color, 3.8, "");
    }
    let cusp = map.map(offset.position_at(0.5).unwrap());
    dot(&mut out, cusp, 5.5, INK, BG);
    text(&mut out, cusp.x + 9., cusp.y - 8., "cusp", 12., INK, "");
    text(
        &mut out,
        28.,
        320.,
        "Teal / orange: opposite traversal",
        12.5,
        MUTED,
        "",
    );
    text(&mut out, 362., 64., "Signed speed q(s)", 15., INK, "");
    let (x0, x1, y0, dy) = (368., 574., 190., 85.);
    line(
        &mut out,
        Point::new(x0, y0),
        Point::new(x1, y0),
        GRID,
        1.5,
        "",
    );
    line(
        &mut out,
        Point::new(x0, y0 - dy),
        Point::new(x0, y0 + dy),
        GRID,
        1.5,
        "",
    );
    let xm = (x0 + x1) * 0.5;
    line(
        &mut out,
        Point::new(x0, y0 - dy),
        Point::new(xm, y0),
        TEAL,
        3.5,
        "",
    );
    line(
        &mut out,
        Point::new(xm, y0),
        Point::new(x1, y0 + dy),
        ORANGE,
        3.5,
        "",
    );
    dot(&mut out, Point::new(xm, y0), 5., INK, BG);
    text(&mut out, x0 + 5., y0 - dy - 11., "+1", 12., MUTED, "");
    text(&mut out, x1 - 14., y0 + dy + 20., "−1", 12., MUTED, "");
    text(&mut out, xm - 14., y0 + 20., "s* = 1", 12., INK, "");
    text(
        &mut out,
        363.,
        320.,
        "q = 1 − dκ; zero at the cusp",
        12.5,
        MUTED,
        "",
    );
    text(&mut out, 630., 64., "Circular collapse", 15., INK, "");
    let circle = Clothoid::circle_arc(Pose::default(), 1., 2. * PI).unwrap();
    let center = circle
        .offset_with_cusps(1.)
        .unwrap()
        .position_at(0.)
        .unwrap();
    let circle_path = sample(&circle, 240);
    let m = Mapping::new(&circle_path, 643., 86., 218., 218.);
    stroke_path(
        &mut out,
        &circle_path,
        |p| m.map(p),
        MUTED,
        2.5,
        r#"stroke-dasharray="6 5""#,
    );
    let mp = m.map(center);
    for s in [0., PI / 2., PI, 3. * PI / 2.] {
        line(
            &mut out,
            m.map(circle.position_at(s).unwrap()),
            mp,
            GRID,
            1.5,
            "",
        );
    }
    dot(&mut out, mp, 7., ORANGE, BG);
    text(&mut out, mp.x + 10., mp.y - 10., "center", 12., ORANGE, "");
    text(
        &mut out,
        630.,
        320.,
        "d = radius; offset length = 0",
        12.5,
        MUTED,
        "",
    );
    finish(out)
}

fn geometry_detail() -> String {
    let c = Clothoid::new(Pose::new(0., 0., 0.12), -0.15, 0.18, 4.2).unwrap();
    let p = sample(&c, 320);
    let offset = c.offset(0.45).unwrap();
    let po = sample(&offset, 320);
    let q = c.offset_position_at(2., -0.8).unwrap();
    let projection = c.project(q).unwrap();
    let bbox = c.bounding_box().unwrap();
    let mut range = p.clone();
    range.extend(po.iter().copied());
    range.extend([q, projection.point, bbox.min(), bbox.max()]);
    let m = Mapping::new(&range, 40., 85., 520., 206.);
    let mut out = figure(
        900,
        328,
        "Geometric queries on a clothoid",
        "The base curve, its axis-aligned box, the left-hand parallel curve, and a query point connected to its nearest point by a normal segment.",
    );
    text(
        &mut out,
        28.,
        39.,
        "One curve, many geometric operations",
        24.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        28.,
        65.,
        "ISO offset, projection and a tight bounding box",
        15.,
        MUTED,
        "",
    );
    let b0 = m.map(Point::new(bbox.min().x, bbox.max().y));
    let b1 = m.map(Point::new(bbox.max().x, bbox.min().y));
    write!(out,r#"<rect x="{:.3}" y="{:.3}" width="{:.3}" height="{:.3}" fill="none" stroke="{MUTED}" stroke-width="1.5" stroke-dasharray="6 5"/>"#,b0.x,b0.y,b1.x-b0.x,b1.y-b0.y).unwrap();
    stroke_path(&mut out, &p, |p| m.map(p), ORANGE, 5.1, "");
    stroke_path(
        &mut out,
        &po,
        |p| m.map(p),
        TEAL,
        4.,
        r#"stroke-dasharray="8 5""#,
    );
    let a = m.map(projection.point);
    let b = m.map(q);
    line(&mut out, a, b, INK, 1.8, r#"stroke-dasharray="4 4""#);
    dot(&mut out, a, 5., INK, BG);
    dot(&mut out, b, 5.5, BG, INK);
    text(
        &mut out,
        b.x + 13.,
        b.y + 7.,
        "q",
        16.,
        INK,
        r#"font-weight="600""#,
    );
    text(&mut out, a.x + 11., a.y - 12., "r(s*)", 15., INK, "");
    line(
        &mut out,
        Point::new(590., 76.),
        Point::new(590., 304.),
        GRID,
        1.2,
        "",
    );
    for (y, title, color, dash) in [
        (100., "Base clothoid  r(s)", ORANGE, ""),
        (
            146.,
            "Left offset  r_d(s)",
            TEAL,
            r#"stroke-dasharray="7 4""#,
        ),
        (192., "AABB", MUTED, r#"stroke-dasharray="6 5""#),
        (
            238.,
            "Projection distance",
            INK,
            r#"stroke-dasharray="4 4""#,
        ),
    ] {
        line(
            &mut out,
            Point::new(614., y),
            Point::new(655., y),
            color,
            3.,
            dash,
        );
        text(&mut out, 669., y + 5., title, 16., INK, "");
    }
    dot(&mut out, Point::new(634., 281.), 4.5, BG, INK);
    text(&mut out, 669., 286., "Query point", 16., INK, "");
    finish(out)
}

fn bbox_outline(
    out: &mut String,
    b: BoundingBox,
    m: Mapping,
    stroke: (&str, f64, &str),
    interior: (&str, f64),
) {
    let (color, width, dash) = stroke;
    let (fill, opacity) = interior;
    let a = m.map(Point::new(b.min().x, b.max().y));
    let c = m.map(Point::new(b.max().x, b.min().y));
    write!(out,r#"<rect x="{:.3}" y="{:.3}" width="{:.3}" height="{:.3}" fill="{fill}" fill-opacity="{opacity}" stroke="{color}" stroke-width="{width}" {dash}/>"#,a.x,a.y,c.x-a.x,c.y-a.y).unwrap();
}

fn aabb_hierarchy() -> String {
    let points: Vec<_> = (0..=16)
        .map(|i| Point::new(i as f64, 1.6 * (i as f64 * 0.42).sin()))
        .collect();
    let spline = ClothoidSpline::interpolate(&points).unwrap();
    let curve = spline.as_composite();
    assert_eq!(curve.segments().len(), 16);
    let boxes: Vec<_> = curve
        .segments()
        .iter()
        .map(|s| s.bounding_box().unwrap())
        .collect();
    let tree = curve.spatial_index().unwrap();
    let range = BoundingBox::new(Point::new(9.1, -2.0), Point::new(10.8, 2.0)).unwrap();
    let hits = tree.query(&range);
    let p = sample(&spline, 300);
    let mut extent = p.clone();
    extent.extend([range.min(), range.max()]);
    let m = Mapping::new(&extent, 26., 95., 466., 166.);
    let mut out = figure(
        900,
        350,
        "AABB hierarchy and query pruning",
        "A spline with sixteen segments split into four spatial leaves. A query intersects one leaf; its branch is highlighted and other branches are muted.",
    );
    text(
        &mut out,
        26.,
        37.,
        "Spatial bounds",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        26.,
        62.,
        "16 clothoid segments; four leaves",
        15.,
        MUTED,
        "",
    );
    text(
        &mut out,
        527.,
        37.,
        "Median-split hierarchy",
        23.,
        INK,
        r#"font-weight="700""#,
    );
    text(
        &mut out,
        527.,
        62.,
        "Explore only overlapping branches",
        14.,
        MUTED,
        "",
    );
    line(
        &mut out,
        Point::new(506., 24.),
        Point::new(506., 326.),
        GRID,
        1.3,
        "",
    );
    let groups: Vec<_> = boxes
        .chunks(4)
        .map(|b| b[1..].iter().fold(b[0], |a, b| a.union(b)))
        .collect();
    bbox_outline(
        &mut out,
        tree.bounding_box().unwrap(),
        m,
        (MUTED, 1.1, r#"stroke-dasharray="5 5""#),
        ("none", 0.),
    );
    for (i, group) in groups.iter().enumerate() {
        let active = group.intersects(&range);
        bbox_outline(
            &mut out,
            *group,
            m,
            (if active { TEAL } else { "#668087" }, 1.7, ""),
            (if active { TEAL } else { "#668087" }, 0.08),
        );
        let center = Point::new((group.min().x + group.max().x) / 2., group.min().y);
        let q = m.map(center);
        let label = format!("{}–{}", i * 4, i * 4 + 3);
        text(
            &mut out,
            q.x,
            if active {
                q.y.max(m.map(range.min()).y) + 18.
            } else {
                q.y + 18.
            },
            &label,
            13.,
            MUTED,
            r#"text-anchor="middle""#,
        );
    }
    bbox_outline(&mut out, range, m, (ORANGE, 2., ""), (ORANGE, 0.16));
    let upper = m.map(Point::new(
        (range.min().x + range.max().x) / 2.,
        range.max().y,
    ));
    text(
        &mut out,
        upper.x,
        upper.y - 8.,
        "query",
        13.,
        ORANGE,
        r#"text-anchor="middle""#,
    );
    for (i, seg) in curve.segments().iter().enumerate() {
        stroke_path(
            &mut out,
            &sample(seg, 50),
            |p| m.map(p),
            if hits.contains(&i) { ORANGE } else { TEAL },
            if hits.contains(&i) { 5.2 } else { 3.3 },
            "",
        );
    }
    for p in points {
        dot(&mut out, m.map(p), 2.7, INK, BG);
    }
    let label = format!("Region query: {} candidate segments", hits.len());
    text(
        &mut out,
        26.,
        304.,
        &label,
        15.,
        INK,
        r#"font-weight="600""#,
    );
    text(
        &mut out,
        26.,
        325.,
        "Orange = query region &amp; candidate arcs",
        13.,
        MUTED,
        "",
    );

    let root = Point::new(703., 100.);
    let middle = [Point::new(606., 170.), Point::new(800., 170.)];
    let leaves = [
        Point::new(551., 247.),
        Point::new(650., 247.),
        Point::new(749., 247.),
        Point::new(848., 247.),
    ];
    let active: Vec<_> = groups.iter().map(|b| b.intersects(&range)).collect();
    let mid_active = [active[0] || active[1], active[2] || active[3]];
    for (i, p) in middle.iter().enumerate() {
        line(
            &mut out,
            Point::new(root.x, root.y + 17.),
            Point::new(p.x, p.y - 17.),
            if mid_active[i] { TEAL } else { GRID },
            2.,
            "",
        );
        for j in 0..2 {
            let leaf = leaves[i * 2 + j];
            line(
                &mut out,
                Point::new(p.x, p.y + 17.),
                Point::new(leaf.x, leaf.y - 17.),
                if active[i * 2 + j] { TEAL } else { GRID },
                2.,
                "",
            );
        }
    }
    let node = |out: &mut String, p: Point, label: &str, w: f64, is_active: bool| {
        let fill = if is_active { "#255451" } else { "#203d44" };
        let stroke = if is_active { TEAL } else { GRID };
        write!(out,r#"<rect x="{:.1}" y="{:.1}" width="{w}" height="34" rx="8" fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>"#,p.x-w/2.,p.y-17.).unwrap();
        text(
            out,
            p.x,
            p.y + 5.,
            label,
            14.,
            if is_active { INK } else { MUTED },
            r#"text-anchor="middle" font-weight="600""#,
        );
    };
    node(&mut out, root, "0–15", 88., true);
    node(&mut out, middle[0], "0–7", 76., mid_active[0]);
    node(&mut out, middle[1], "8–15", 76., mid_active[1]);
    for (i, p) in leaves.into_iter().enumerate() {
        node(
            &mut out,
            p,
            &format!("{}–{}", i * 4, i * 4 + 3),
            72.,
            active[i],
        );
    }
    line(
        &mut out,
        Point::new(533., 308.),
        Point::new(556., 308.),
        TEAL,
        3.,
        "",
    );
    text(&mut out, 565., 313., "Explore", 14., INK, "");
    line(
        &mut out,
        Point::new(666., 308.),
        Point::new(689., 308.),
        GRID,
        3.,
        "",
    );
    text(&mut out, 699., 313., "Prune", 14., MUTED, "");
    finish(out)
}

fn quasi_g2_smoothing() -> String {
    let points = [
        Point::new(0., 0.),
        Point::new(1., 0.5),
        Point::new(2.5, 1.2),
        Point::new(4., 0.3),
        Point::new(5., 0.6),
    ];
    let original = CompositeCurve::interpolate_g1(&points).unwrap();
    let result = original.smooth_quasi_g2(100, 1e-10).unwrap();
    let mut out = figure(
        900,
        440,
        "Quasi-G² smoothing",
        "Two curves through identical waypoints. The original curvature profile has jumps; after smoothing the joins share curvature.",
    );
    text(
        &mut out,
        28.,
        39.,
        "Smooth the joins, keep the waypoints",
        24.,
        INK,
        r#"font-weight="700""#,
    );
    let mut all = sample(&original, 250);
    all.extend(sample(&result.curve, 250));
    let m = Mapping::new(&all, 55., 63., 790., 145.);
    stroke_path(
        &mut out,
        &sample(&original, 250),
        |p| m.map(p),
        ORANGE,
        4.,
        r#"stroke-dasharray="7 6""#,
    );
    stroke_path(
        &mut out,
        &sample(&result.curve, 250),
        |p| m.map(p),
        TEAL,
        2.5,
        "",
    );
    for p in points {
        dot(&mut out, m.map(p), 4.8, INK, BG);
    }
    text(
        &mut out,
        28.,
        225.,
        "Before: G¹",
        17.,
        ORANGE,
        r#"font-weight="600""#,
    );
    text(
        &mut out,
        475.,
        225.,
        "After: quasi-G²",
        17.,
        TEAL,
        r#"font-weight="600""#,
    );
    let ks = original
        .segments()
        .iter()
        .chain(result.curve.segments())
        .flat_map(|c| [c.initial_curvature(), c.end().unwrap().curvature]);
    let (lo, hi) = ks.fold((0.0_f64, 0.0_f64), |(lo, hi), k| (lo.min(k), hi.max(k)));
    for (c, x, color) in [(&original, 44., ORANGE), (&result.curve, 491., TEAL)] {
        let map = |p: Point| {
            Point::new(
                x + 365. * p.x,
                385. - 130. * (p.y - lo) / (hi - lo).max(0.01),
            )
        };
        let y0 = map(Point::new(0., 0.)).y;
        line(
            &mut out,
            Point::new(x, y0),
            Point::new(x + 365., y0),
            MUTED,
            1.,
            r#"stroke-dasharray="4 4""#,
        );
        text(&mut out, x - 18., y0 + 4., "0", 12., MUTED, "");
        let mut begin = 0.;
        let mut previous: Option<Point> = None;
        for (segment, &end) in c.segments().iter().zip(c.segment_ends()) {
            let a = map(Point::new(begin / c.length(), segment.initial_curvature()));
            let b = map(Point::new(
                end / c.length(),
                segment.end().unwrap().curvature,
            ));
            if let Some(p) = previous {
                line(&mut out, p, a, MUTED, 1.5, r#"stroke-dasharray="3 3""#);
            }
            line(&mut out, a, b, color, 3.5, "");
            dot(&mut out, a, 3.5, color, BG);
            dot(&mut out, b, 3.5, color, BG);
            previous = Some(b);
            begin = end;
        }
        text(
            &mut out,
            x + 182.5,
            407.,
            "normalized arc length s/L",
            13.,
            MUTED,
            r#"text-anchor="middle""#,
        );
    }
    text(
        &mut out,
        28.,
        431.,
        "Signed curvature κ(s); common vertical scale",
        13.,
        MUTED,
        "",
    );
    finish(out)
}

fn adaptive_sampling() -> String {
    let curve = Clothoid::new(Pose::default(), -0.25, 0.25, 6.).unwrap();
    let points = sample(&curve, 400);
    let uniform: Vec<_> = (0..=12).map(|i| 0.5 * i as f64).collect();
    let adaptive = curve.adaptive_parameters(0.5, 0.25).unwrap();
    let mut out = figure(
        900,
        340,
        "Adaptive clothoid sampling",
        "Uniform samples at fixed arc-length spacing versus adaptive parameters bounded by total turning angle and step length.",
    );
    text(
        &mut out,
        28.,
        39.,
        "Adaptive sampling follows curvature",
        24.,
        INK,
        r#"font-weight="700""#,
    );
    for (x, label, samples, color) in [
        (28., "Uniform arc length", &uniform, ORANGE),
        (475., "Distance + heading bounds", &adaptive, TEAL),
    ] {
        text(&mut out, x, 68., label, 17., color, r#"font-weight="600""#);
        let map = Mapping::new(&points, x + 15., 85., 365., 190.);
        stroke_path(&mut out, &points, |p| map.map(p), MUTED, 2., "");
        let polygon: Vec<_> = samples
            .iter()
            .map(|&s| curve.position_at(s).unwrap())
            .collect();
        stroke_path(&mut out, &polygon, |p| map.map(p), color, 2.4, "");
        for p in polygon {
            dot(&mut out, map.map(p), 3.5, color, BG);
        }
        text(
            &mut out,
            x,
            305.,
            &format!("{} points", samples.len()),
            15.,
            INK,
            "",
        );
        text(
            &mut out,
            x,
            325.,
            if x < 100. {
                "Δs = 0.5"
            } else {
                "Δs ≤ 0.5, total turn ≤ 0.25 rad"
            },
            14.,
            MUTED,
            "",
        );
    }
    finish(out)
}

fn main() -> std::io::Result<()> {
    fs::create_dir_all("docs/assets")?;
    fs::write("docs/assets/clothoid-logo.svg", logo())?;
    fs::write("docs/assets/euler-spiral.svg", euler_diagram())?;
    fs::write("docs/assets/curve-examples.svg", showcase())?;
    fs::write("docs/assets/fresnel-regimes.svg", fresnel_regimes())?;
    fs::write("docs/assets/hermite-fitting.svg", hermite_fitting())?;
    fs::write("docs/assets/g2-alternatives.svg", g2_alternatives())?;
    fs::write("docs/assets/g2-fixed-lengths.svg", g2_fixed_lengths())?;
    fs::write("docs/assets/spline-curvature.svg", spline_curvature())?;
    fs::write("docs/assets/quasi-g2-smoothing.svg", quasi_g2_smoothing())?;
    fs::write("docs/assets/adaptive-sampling.svg", adaptive_sampling())?;
    fs::write("docs/assets/spline-optimization.svg", spline_optimization())?;
    fs::write("docs/assets/biarc-optimization.svg", biarc_optimization())?;
    fs::write("docs/assets/biarc-periodic.svg", biarc_periodic())?;
    fs::write("docs/assets/geometry-detail.svg", geometry_detail())?;
    fs::write("docs/assets/singular-offsets.svg", singular_offsets())?;
    fs::write("docs/assets/path-families.svg", path_families())?;
    fs::write(
        "docs/assets/additional-constructors.svg",
        additional_constructors(),
    )?;
    fs::write("docs/assets/aabb-hierarchy.svg", aabb_hierarchy())?;
    println!("Regenerated README and technical documentation SVG assets.");
    Ok(())
}
