//! Angular and distance-limited adaptive sampling.

use crate::{
    Clothoid, CompositeCurve, Error,
    query::{MAX_QUERY_NODES, check_tolerance},
};

impl Clothoid {
    /// Base arc-length parameters including both endpoints, with a maximum
    /// step in arc length and a maximum total heading variation per step.
    pub fn adaptive_parameters(&self, max_step: f64, max_angle: f64) -> Result<Vec<f64>, Error> {
        self.offset_adaptive_parameters(0., max_step, max_angle)
    }

    /// Adaptive sampling of an ISO offset, returning original base parameters.
    /// Each interval bounds offset arc length and base heading variation.
    /// Inflections and offset cusps are included explicitly.
    pub fn offset_adaptive_parameters(
        &self,
        distance: f64,
        max_step: f64,
        max_angle: f64,
    ) -> Result<Vec<f64>, Error> {
        if !distance.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        check_tolerance(max_step)?;
        check_tolerance(max_angle)?;
        let length = self.length();
        if length == 0. {
            return Ok(vec![0.]);
        }
        let k0 = self.initial_curvature();
        let dk = self.curvature_rate();
        let mut cuts = vec![0., length];
        if dk != 0. {
            let inflection = -k0 / dk;
            if inflection > 0. && inflection < length {
                cuts.push(inflection);
            }
            if distance != 0. {
                let cusp = (distance.recip() - k0) / dk;
                if cusp > 0. && cusp < length {
                    cuts.push(cusp);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut out = vec![0.];
        for bounds in cuts.windows(2) {
            let mut stack = vec![(bounds[0], bounds[1])];
            while let Some((a, b)) = stack.pop() {
                let (ka, kb) = (self.curvature_at(a)?, self.curvature_at(b)?);
                let h = b - a;
                let speed = (-distance)
                    .mul_add(ka, 1.)
                    .abs()
                    .max((-distance).mul_add(kb, 1.).abs());
                let curvature = ka.abs().max(kb.abs());
                if h * speed <= max_step && h * curvature <= max_angle {
                    out.push(b);
                    if out.len() > MAX_QUERY_NODES {
                        return Err(Error::QueryLimit);
                    }
                } else {
                    let m = a + 0.5 * h;
                    if m <= a || m >= b || out.len() + stack.len() >= MAX_QUERY_NODES {
                        return Err(Error::QueryLimit);
                    }
                    stack.push((m, b));
                    stack.push((a, m));
                }
            }
        }
        Ok(out)
    }
}

impl CompositeCurve {
    /// Adaptive base sampling preserving all segment joins.
    pub fn adaptive_parameters(&self, max_step: f64, max_angle: f64) -> Result<Vec<f64>, Error> {
        self.offset_adaptive_parameters(0., max_step, max_angle)
    }

    /// Adaptive ISO sampling of each constituent segment. The base parameters
    /// preserve segment joins; discontinuous offset corners are not bridged.
    pub fn offset_adaptive_parameters(
        &self,
        distance: f64,
        max_step: f64,
        max_angle: f64,
    ) -> Result<Vec<f64>, Error> {
        let mut out = vec![0.];
        for (i, c) in self.segments().iter().enumerate() {
            for s in c
                .offset_adaptive_parameters(distance, max_step, max_angle)?
                .into_iter()
                .skip(1)
            {
                let global = self.global_parameter(i, s);
                if global <= *out.last().unwrap() {
                    return Err(Error::NumericalRange);
                }
                out.push(global);
                if out.len() > MAX_QUERY_NODES {
                    return Err(Error::QueryLimit);
                }
            }
        }
        Ok(out)
    }
}
