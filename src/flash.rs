//! Flash calculations: split a feed into liquid and vapour at a temperature and pressure.
//!
//! The vapour fraction comes from the Rachford Rice equation; for a non ideal liquid the K
//! values are updated from the new liquid by successive substitution until they settle.

use crate::error::{Error, Result};
use crate::numeric::{brent, normalise};
use crate::vle::Mixture;

/// Which phases a flash ended in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phase {
    /// At or below the bubble point.
    Liquid,
    /// Between the bubble and dew points.
    TwoPhase,
    /// At or above the dew point.
    Vapour,
}

impl Phase {
    pub fn describe(self) -> &'static str {
        match self {
            Phase::Liquid => "all liquid",
            Phase::TwoPhase => "two phase",
            Phase::Vapour => "all vapour",
        }
    }
}

/// The outcome of a flash.
#[derive(Debug, Clone, PartialEq)]
pub struct Flash {
    /// K
    pub t: f64,
    /// kPa
    pub p: f64,
    /// Moles of vapour per mole of feed.
    pub vapour_fraction: f64,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub phase: Phase,
}

/// The fraction of feed `z` vaporised for K values `k`, or `None` when the feed would stay a
/// single phase (all liquid or all vapour) at these K values.
pub fn rachford_rice(z: &[f64], k: &[f64]) -> Option<f64> {
    let f = |b: f64| -> f64 {
        z.iter()
            .zip(k)
            .map(|(z, k)| z * (k - 1.0) / (1.0 + b * (k - 1.0)))
            .sum()
    };
    let (f0, f1) = (f(0.0), f(1.0));
    if f0 <= 0.0 || f1 >= 0.0 {
        return None;
    }
    brent("Rachford Rice", f, 0.0, 1.0, 1e-14).ok()
}

fn phases(z: &[f64], k: &[f64], beta: f64) -> (Vec<f64>, Vec<f64>) {
    let x: Vec<f64> = z
        .iter()
        .zip(k)
        .map(|(z, k)| z / (1.0 + beta * (k - 1.0)))
        .collect();
    let y = x.iter().zip(k).map(|(x, k)| x * k).collect();
    (x, y)
}

/// Flash feed `z` at `t` kelvin and `p` kPa.
pub fn isothermal(mix: &Mixture, z: &[f64], t: f64, p: f64) -> Result<Flash> {
    let z = normalise(z)?;
    let bubble = mix.bubble_t(&z, p)?;
    if t <= bubble.t {
        return Ok(Flash {
            t,
            p,
            vapour_fraction: 0.0,
            x: z.clone(),
            y: bubble.y,
            phase: Phase::Liquid,
        });
    }
    let dew = mix.dew_t(&z, p)?;
    if t >= dew.t {
        return Ok(Flash {
            t,
            p,
            vapour_fraction: 1.0,
            x: dew.x,
            y: z,
            phase: Phase::Vapour,
        });
    }
    // start from the liquid halfway between the feed and the dew liquid
    let mut x: Vec<f64> = z.iter().zip(&dew.x).map(|(a, b)| 0.5 * (a + b)).collect();
    const LIMIT: usize = 500;
    for _ in 0..LIMIT {
        let k = mix.k_values(&x, t, p);
        let beta = rachford_rice(&z, &k).ok_or_else(|| {
            Error::range(
                "the flash fell out of the two phase region between its bubble and dew points",
            )
        })?;
        let (nx, ny) = phases(&z, &k, beta);
        let nx = normalise(&nx)?;
        let change = nx
            .iter()
            .zip(&x)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        x = nx;
        if change < 1e-11 {
            return Ok(Flash {
                t,
                p,
                vapour_fraction: beta,
                x,
                y: normalise(&ny)?,
                phase: Phase::TwoPhase,
            });
        }
    }
    Err(Error::NoConvergence {
        what: "flash",
        iterations: LIMIT,
    })
}

/// Flash feed `z` at `p` kPa to the temperature that vaporises the fraction `beta` of it.
pub fn at_fraction(mix: &Mixture, z: &[f64], beta: f64, p: f64) -> Result<Flash> {
    if !(0.0..=1.0).contains(&beta) {
        return Err(Error::range(format!(
            "a vapour fraction of {beta} is outside 0 to 1"
        )));
    }
    let z = normalise(z)?;
    let bubble = mix.bubble_t(&z, p)?;
    let dew = mix.dew_t(&z, p)?;
    if beta == 0.0 {
        return isothermal(mix, &z, bubble.t, p);
    }
    if beta == 1.0 {
        return isothermal(mix, &z, dew.t, p);
    }
    let gap = |t: f64| {
        isothermal(mix, &z, t, p)
            .map(|f| f.vapour_fraction - beta)
            .unwrap_or(f64::NAN)
    };
    let t = brent("flash temperature", gap, bubble.t, dew.t, 1e-9)?;
    isothermal(mix, &z, t, p)
}
