//! Binary azeotropes: liquid fractions where the vapour matches the liquid.

use crate::error::{Error, Result};
use crate::numeric::brent;
use crate::vle::Mixture;

/// Whether the azeotrope boils below or above both pure components.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Positive deviation from Raoult's law: the mixture boils lowest here.
    MinimumBoiling,
    /// Negative deviation: the mixture boils highest here.
    MaximumBoiling,
}

impl Kind {
    pub fn describe(self) -> &'static str {
        match self {
            Kind::MinimumBoiling => "minimum boiling",
            Kind::MaximumBoiling => "maximum boiling",
        }
    }
}

/// One binary azeotrope at a fixed pressure.
#[derive(Debug, Clone, PartialEq)]
pub struct Azeotrope {
    /// Liquid (and vapour) fraction of the first component.
    pub x: f64,
    /// Boiling temperature, K.
    pub t: f64,
    /// kPa
    pub p: f64,
    pub kind: Kind,
}

/// Below this relative volatility a separation needs superfractionation: a hundred stages or more.
const PINCH_ALPHA: f64 = 1.1;

/// Every azeotrope of a binary at `p` kPa, found by scanning y - x on a fine grid and
/// refining each sign change.
pub fn find(mix: &Mixture, p: f64) -> Result<Vec<Azeotrope>> {
    if mix.len() != 2 {
        return Err(Error::spec("azeotropes are found for binaries only"));
    }
    let gap = |x1: f64| -> f64 {
        mix.bubble_t(&[x1, 1.0 - x1], p)
            .map(|e| e.y[0] - x1)
            .unwrap_or(f64::NAN)
    };
    const STEPS: usize = 400;
    let grid: Vec<f64> = (1..STEPS).map(|i| i as f64 / STEPS as f64).collect();
    let values: Vec<f64> = grid.iter().map(|&x| gap(x)).collect();
    let pure_lo = mix
        .bubble_t(&[1.0, 0.0], p)?
        .t
        .min(mix.bubble_t(&[0.0, 1.0], p)?.t);
    let mut out = Vec::new();
    for i in 1..grid.len() {
        let (a, b) = (values[i - 1], values[i]);
        if !(a.is_finite() && b.is_finite()) || a.signum() == b.signum() {
            continue;
        }
        let x = brent("azeotrope", gap, grid[i - 1], grid[i], 1e-10)?;
        let t = mix.bubble_t(&[x, 1.0 - x], p)?.t;
        let kind = if t < pure_lo {
            Kind::MinimumBoiling
        } else {
            Kind::MaximumBoiling
        };
        out.push(Azeotrope { x, t, p, kind });
    }
    Ok(out)
}

/// The smallest relative volatility of the first component to the second across the range,
/// with the liquid fraction where it occurs. A value close to one without an azeotrope marks
/// a pinch that will need many stages.
pub fn tightest(mix: &Mixture, p: f64) -> Result<(f64, f64)> {
    if mix.len() != 2 {
        return Err(Error::spec("the volatility scan is for binaries only"));
    }
    let mut best = (f64::INFINITY, 0.0);
    for i in 0..=200 {
        let x1 = i as f64 / 200.0;
        let e = mix.bubble_t(&[x1, 1.0 - x1], p)?;
        let a = mix.alpha(0, 1, &e.x, e.t, p);
        let distance = if a >= 1.0 { a } else { 1.0 / a };
        if distance < best.0 {
            best = (distance, x1);
        }
    }
    Ok(best)
}

/// True when the tightest volatility is close enough to one to call it a pinch.
pub fn is_pinched(alpha: f64) -> bool {
    alpha < PINCH_ALPHA
}
