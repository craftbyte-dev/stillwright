//! Vapour recompression: compress the overhead vapour until it condenses hot enough to boil
//! the bottoms, so the reboiler and condenser become one exchanger and steam gives way to
//! power. It pays when the temperature lift across the column is small.
//!
//! The vapour is an ideal gas with the heat capacity of its components; the compressor work
//! is the isentropic work over an isentropic efficiency.

use crate::design::Summary;
use crate::error::{Error, Result};
use crate::numeric::{brent, normalise};
use crate::spec::Column;
use crate::units::GAS_CONSTANT;
use crate::utilities::{self, Prices};

/// The recompression scheme and what it saves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeatPump {
    /// Temperature the compressed vapour must condense at, K.
    pub condense_at: f64,
    /// Suction and discharge pressures, kPa.
    pub suction: f64,
    pub discharge: f64,
    /// Discharge temperature, K.
    pub t_discharge: f64,
    /// Compressor power, kW.
    pub power: f64,
    /// Condenser duty over compressor power.
    pub cop: f64,
    /// Yearly cost of the power and of the steam it replaces.
    pub power_cost: f64,
    pub steam_cost: f64,
}

impl HeatPump {
    pub fn pressure_ratio(&self) -> f64 {
        self.discharge / self.suction
    }

    pub fn saving(&self) -> f64 {
        self.steam_cost - self.power_cost
    }
}

/// Evaluate recompression of a designed column's overhead.
pub fn evaluate(
    col: &Column,
    d: &Summary,
    approach: f64,
    efficiency: f64,
    power_price: f64,
    prices: Prices,
) -> Result<HeatPump> {
    if !(efficiency > 0.0 && efficiency <= 1.0) || approach < 0.0 {
        return Err(Error::spec(
            "give an efficiency in 0 to 1 and a non negative approach",
        ));
    }
    let xd = normalise(&d.d)?;
    let suction = col.p;
    let t1 = d.duties.t_condenser_in;
    let condense_at = d.duties.t_reboiler + approach;
    // the discharge pressure: where the overhead vapour's dew point reaches condense_at
    let gap = |lnp: f64| {
        col.mix
            .dew_t(&xd, lnp.exp())
            .map(|e| e.t - condense_at)
            .unwrap_or(f64::NAN)
    };
    let discharge = brent(
        "recompression pressure",
        gap,
        suction.ln(),
        (suction * 200.0).ln(),
        1e-10,
    )?
    .exp();
    let cp: f64 = col
        .mix
        .components
        .iter()
        .zip(&xd)
        .map(|(c, x)| x * c.cp_vapour)
        .sum();
    let k = cp / (cp - GAS_CONSTANT);
    let e = (k - 1.0) / k;
    let ratio = discharge / suction;
    let ideal = GAS_CONSTANT * t1 / e * (ratio.powf(e) - 1.0);
    let work = ideal / efficiency;
    let power = d.v * work / 3600.0;
    let t_discharge = t1 + (t1 * (ratio.powf(e) - 1.0)) / efficiency;
    let steam = utilities::draw(&d.duties, prices)?;
    let steam_cost = prices.hours * steam.steam / 1000.0 * prices.steam;
    Ok(HeatPump {
        condense_at,
        suction,
        discharge,
        t_discharge,
        power,
        cop: d.duties.condenser / power,
        power_cost: prices.hours * power * power_price,
        steam_cost,
    })
}
