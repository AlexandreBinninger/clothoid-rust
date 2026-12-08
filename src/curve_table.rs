//! Lightweight interoperability with upstream ClothoidList text formats.

use crate::{Clothoid, CompositeCurve, Continuity, CurveSample, Error, Pose};
use std::fmt::Write;

impl CompositeCurve {
    /// Serialize upstream's export_table format: x, y, theta0, kappa0,
    /// dkappa, L. Decimal values round-trip exactly as f64.
    pub fn export_table(&self) -> String {
        let mut out = String::from("x\ty\ttheta0\tkappa0\tdkappa\tL\n");
        for c in self.segments() {
            let p = c.start();
            writeln!(
                &mut out,
                "{}\t{}\t{}\t{}\t{}\t{}",
                p.position.x,
                p.position.y,
                p.heading,
                c.initial_curvature(),
                c.curvature_rate(),
                c.length()
            )
            .unwrap();
        }
        out
    }

    /// Read a whitespace-delimited upstream export_table, with or without
    /// its header. Ignore blank and comment lines. Validate all joins at
    /// the caller-selected continuity level.
    pub fn from_table(table: &str, continuity: Continuity) -> Result<Self, Error> {
        let mut segments = Vec::new();
        let mut lines = records(table);
        let first = lines.next().ok_or(Error::EmptyCurve)?;
        let mut add = |line: &str| -> Result<(), Error> {
            let [x, y, theta, k, dk, l] = parse_row(line)?;
            segments.push(Clothoid::new(Pose::new(x, y, theta), k, dk, l)?);
            Ok(())
        };
        if !first
            .split_whitespace()
            .eq(["x", "y", "theta0", "kappa0", "dkappa", "L"])
        {
            add(first)?;
        }
        for line in lines {
            add(line)?;
        }
        Self::new(segments, continuity)
    }

    /// Upstream save format: two endpoint-state rows per segment.
    /// This format omits length and curvature rate and is not lossless
    /// for winding or coincident-endpoint arcs; use export_table instead
    /// for exact round trips.
    pub fn save_endpoints(&self) -> Result<String, Error> {
        let mut out = String::from("# x y theta kappa\n");
        for (i, c) in self.segments().iter().enumerate() {
            writeln!(&mut out, "# segment n.{}", i + 1).unwrap();
            for state in [c.sample(0.)?, c.end()?] {
                let p = state.pose;
                writeln!(
                    &mut out,
                    "{}\t{}\t{}\t{}",
                    p.position.x, p.position.y, p.heading, state.curvature
                )
                .unwrap();
            }
        }
        out.push_str("# EOF\n");
        Ok(out)
    }

    /// Read upstream save format by G¹ refitting each pair of endpoint
    /// states, checking both dimensionless curvature discrepancies against
    /// the positive tolerance. Malformed or incomplete records are rejected
    /// rather than silently dropping segments.
    pub fn from_endpoint_table(
        table: &str,
        continuity: Continuity,
        tolerance: f64,
    ) -> Result<Self, Error> {
        crate::query::check_tolerance(tolerance)?;
        let mut lines = records(table);
        let mut segments = Vec::new();
        let parse = |line| -> Result<CurveSample, Error> {
            let [x, y, theta, k] = parse_row(line)?;
            Ok(CurveSample {
                pose: Pose::new(x, y, theta),
                curvature: k,
            })
        };
        while let Some(line) = lines.next() {
            let a = parse(line)?;
            let b = parse(lines.next().ok_or(Error::InvalidCurveTable)?)?;
            let c = Clothoid::fit_g1(a.pose, b.pose)?;
            let e0 = (c.initial_curvature() - a.curvature).abs() * c.length();
            let e1 = (c.end()?.curvature - b.curvature).abs() * c.length();
            if !e0.is_finite() || !e1.is_finite() || e0 > tolerance || e1 > tolerance {
                return Err(Error::NoConvergence);
            }
            segments.push(c);
        }
        Self::new(segments, continuity)
    }
}

fn records(table: &str) -> impl Iterator<Item = &str> {
    table
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
}

fn parse_row<const N: usize>(line: &str) -> Result<[f64; N], Error> {
    let mut values = [0.0_f64; N];
    let mut fields = line.split_whitespace();
    for value in &mut values {
        *value = fields
            .next()
            .ok_or(Error::InvalidCurveTable)?
            .parse()
            .map_err(|_| Error::InvalidCurveTable)?;
        if !value.is_finite() {
            return Err(Error::NonFiniteInput);
        }
    }
    if fields.next().is_some() {
        return Err(Error::InvalidCurveTable);
    }
    Ok(values)
}
