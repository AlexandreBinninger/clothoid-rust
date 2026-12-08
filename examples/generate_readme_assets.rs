//! Regenerate the README's vector illustrations using the actual Rust port.
//! Run from the repository root: cargo run --example generate_readme_assets

use clothoid::{ArcLengthCurve, Clothoid, ClothoidSpline, Point, Pose};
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

fn main() -> std::io::Result<()> {
    fs::create_dir_all("docs/assets")?;
    fs::write("docs/assets/clothoid-logo.svg", logo())?;
    fs::write("docs/assets/euler-spiral.svg", euler_diagram())?;
    fs::write("docs/assets/curve-examples.svg", showcase())?;
    println!("Regenerated README SVG assets.");
    Ok(())
}
