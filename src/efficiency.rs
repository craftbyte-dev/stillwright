//! Tray efficiency and the real trays and height of a column.
//!
//! O'Connell's correlation gives an overall efficiency from the product of the key relative
//! volatility and the feed liquid viscosity (mPa s) at the mean column temperature:
//! E0 = 0.492 (alpha mu)^-0.245. Lewis's relation converts a Murphree vapour efficiency to
//! an overall one when the ratio lambda = m V / L of the equilibrium and operating slopes
//! holds steady.

use crate::design::Summary;
use crate::error::{Error, Result};
use crate::props;
use crate::spec::Column;

/// An overall efficiency and what it was worked from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Efficiency {
    pub overall: f64,
    /// Key relative volatility at the mean temperature.
    pub alpha: f64,
    /// Feed liquid viscosity at the mean temperature, mPa s.
    pub viscosity: f64,
    /// Mean of the top and bottom temperatures, K.
    pub t_mean: f64,
}

/// O'Connell's overall efficiency for a product alpha times mu, capped at one.
pub fn oconnell_value(alpha_mu: f64) -> f64 {
    (0.492 * alpha_mu.powf(-0.245)).min(1.0)
}

/// O'Connell's overall efficiency for a designed column.
pub fn oconnell(col: &Column, d: &Summary) -> Result<Efficiency> {
    let xd = crate::numeric::normalise(&d.d)?;
    let xb = crate::numeric::normalise(&d.b)?;
    let top = col.mix.bubble_t(&xd, col.p)?.t;
    let bottom = col.mix.bubble_t(&xb, col.p)?.t;
    let t = 0.5 * (top + bottom);
    let z = col.z();
    let alpha = col.mix.alpha(col.keys.light, col.keys.heavy, &z, t, col.p);
    let viscosity = props::liquid_viscosity(&col.mix, &z, t);
    Ok(Efficiency {
        overall: oconnell_value(alpha * viscosity),
        alpha,
        viscosity,
        t_mean: t,
    })
}

/// Lewis's overall efficiency from a Murphree vapour efficiency and lambda = m V / L.
pub fn lewis(murphree: f64, lambda: f64) -> f64 {
    if (lambda - 1.0).abs() < 1e-9 {
        return murphree;
    }
    (1.0 + murphree * (lambda - 1.0)).ln() / lambda.ln()
}

/// Spaces above the top tray and below the bottom tray, m.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Allowances {
    /// Vapour disengaging space above the top tray.
    pub top: f64,
    /// Liquid sump and reboiler return below the bottom tray.
    pub bottom: f64,
    /// Extra spacing at the feed tray.
    pub feed: f64,
}

impl Default for Allowances {
    fn default() -> Self {
        Allowances {
            top: 1.2,
            bottom: 1.8,
            feed: 0.3,
        }
    }
}

/// Real trays and the tangent to tangent height of a column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Height {
    /// Real trays, not counting the reboiler.
    pub trays: usize,
    /// Real feed tray counted from the top.
    pub feed_tray: usize,
    /// Tangent to tangent, m.
    pub height: f64,
}

/// Turn equilibrium stages (reboiler included) into real trays and a height.
pub fn height(
    stages: f64,
    feed_stage: usize,
    efficiency: f64,
    spacing: f64,
    allow: Allowances,
) -> Result<Height> {
    if !(efficiency > 0.0 && efficiency <= 1.0) {
        return Err(Error::spec(
            "an overall efficiency lies above 0 and at most 1",
        ));
    }
    let in_column = (stages - 1.0).max(1.0);
    let trays = (in_column / efficiency - 1e-9).ceil() as usize;
    let feed_tray = (((feed_stage.max(1) - 1) as f64 / efficiency).round() as usize + 1).min(trays);
    let height = (trays - 1) as f64 * spacing + allow.top + allow.bottom + allow.feed;
    Ok(Height {
        trays,
        feed_tray,
        height,
    })
}
