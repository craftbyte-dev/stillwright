//! Choosing the operating pressure of a column.
//!
//! The usual order of thought: find the pressure at which the distillate condenses against
//! the cooling medium with a working approach. Below about 2 bar there is nothing gained by
//! going lower, so run at 2 bar; up to about 15 bar a total condenser works; up to about 25
//! bar condense only part of the top vapour; above that the overhead needs a refrigerant.
//! The reboiler then sits at the top pressure plus the condenser and tray pressure drops, and
//! if the bottoms would boil hotter than they may, the whole column comes down in pressure.

use crate::error::{Error, Result};
use crate::numeric::brent;
use crate::vle::Mixture;

/// The pressure below which a column gains nothing by going lower, kPa.
pub const FLOOR: f64 = 202.0;
/// Highest condenser pressure for a total condenser, kPa.
pub const TOTAL_CONDENSER_LIMIT: f64 = 1480.0;
/// Highest condenser pressure for a partial condenser on cooling water, kPa.
pub const PARTIAL_CONDENSER_LIMIT: f64 = 2520.0;

/// How the overhead is condensed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Condenser {
    Total,
    Partial,
    Refrigerated,
}

impl Condenser {
    pub fn describe(self) -> &'static str {
        match self {
            Condenser::Total => "total condenser on the cooling medium",
            Condenser::Partial => "partial condenser on the cooling medium",
            Condenser::Refrigerated => "refrigerated condenser",
        }
    }
}

/// What the column must condense against and how its pressure builds up.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Basis {
    /// Cooling medium supply temperature, K.
    pub coolant: f64,
    /// Temperature approach in the condenser, K.
    pub approach: f64,
    /// Pressure lost through the condenser, kPa.
    pub condenser_drop: f64,
    /// Pressure lost per real tray, kPa.
    pub tray_drop: f64,
    /// Hottest the bottoms may boil, K.
    pub max_bottom: Option<f64>,
}

impl Default for Basis {
    fn default() -> Self {
        Basis {
            coolant: 303.15,
            approach: 10.0,
            condenser_drop: 14.0,
            tray_drop: 0.7,
            max_bottom: None,
        }
    }
}

/// The chosen pressures and why.
#[derive(Debug, Clone, PartialEq)]
pub struct Choice {
    /// Bubble pressure of the distillate at the coolant plus approach, kPa.
    pub condensing: f64,
    pub condenser: Condenser,
    /// Pressure at the condenser, kPa.
    pub reflux_drum: f64,
    /// Pressure at the top tray, kPa.
    pub top: f64,
    /// Pressure at the reboiler, kPa.
    pub bottom: f64,
    /// Bubble point of the bottoms at the reboiler pressure, K.
    pub t_bottom: f64,
    /// True when the bottoms limit pulled the column under the condensing choice.
    pub held_down: bool,
}

/// The bubble pressure of a liquid at `t` kelvin, kPa.
fn bubble_pressure(mix: &Mixture, x: &[f64], t: f64) -> Result<f64> {
    Ok(mix.bubble_p(x, t)?.p)
}

/// Pick the operating pressures for a column with distillate `xd`, bottoms `xb` and `trays`
/// real trays.
pub fn choose(mix: &Mixture, xd: &[f64], xb: &[f64], trays: usize, basis: Basis) -> Result<Choice> {
    let condense_at = basis.coolant + basis.approach;
    let condensing = bubble_pressure(mix, xd, condense_at)?;
    let (condenser, drum) = if condensing < FLOOR {
        (Condenser::Total, FLOOR)
    } else if condensing <= TOTAL_CONDENSER_LIMIT {
        (Condenser::Total, condensing)
    } else if condensing <= PARTIAL_CONDENSER_LIMIT {
        // a partial condenser runs at the dew pressure of the distillate vapour instead
        let dew = mix.dew_p(xd, condense_at)?.p;
        (Condenser::Partial, dew)
    } else {
        (Condenser::Refrigerated, PARTIAL_CONDENSER_LIMIT)
    };
    let column_drop = trays as f64 * basis.tray_drop;
    let mut top = drum + basis.condenser_drop;
    let mut bottom = top + column_drop;
    let mut t_bottom = mix.bubble_t(xb, bottom)?.t;
    let mut held_down = false;
    if let Some(limit) = basis.max_bottom {
        if t_bottom > limit {
            bottom = bubble_pressure(mix, xb, limit)?;
            top = bottom - column_drop;
            if top <= 1.0 {
                return Err(Error::spec(format!(
                    "the bottoms limit needs the reboiler at {bottom:.1} kPa, less than the {column_drop:.1} kPa the trays lose"
                )));
            }
            t_bottom = limit;
            held_down = true;
        }
    }
    Ok(Choice {
        condensing,
        condenser,
        reflux_drum: if held_down {
            top - basis.condenser_drop
        } else {
            drum
        },
        top,
        bottom,
        t_bottom,
        held_down,
    })
}

/// The top pressure at which the distillate condenses at exactly `t` kelvin, kPa, searched
/// over a vacuum to high pressure.
pub fn condensing_pressure(mix: &Mixture, xd: &[f64], t: f64) -> Result<f64> {
    let gap = |lnp: f64| {
        mix.bubble_t(xd, lnp.exp())
            .map(|e| e.t - t)
            .unwrap_or(f64::NAN)
    };
    Ok(brent(
        "condensing pressure",
        gap,
        0.1f64.ln(),
        10_000f64.ln(),
        1e-12,
    )?
    .exp())
}
