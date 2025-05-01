//! Utilities for the condenser and the reboiler, and what they cost to run.
//!
//! Cooling water takes the condenser duty over a set temperature rise. The reboiler takes the
//! lowest steam level whose condensing temperature clears the bottoms by a working approach;
//! above high pressure steam it needs a fired heater or hot oil. Steam saturation uses the
//! water Antoine constants fitted from 99 to 374 C, and its latent heat Watson's relation from
//! 40.66 kJ/mol at 100 C.

use crate::component::Antoine;
use crate::energy::Duties;
use crate::error::{Error, Result};
use crate::units::{ATMOSPHERE, ZERO_CELSIUS};

/// Water's saturation curve above its normal boiling point.
const STEAM: Antoine = Antoine {
    a: 8.14019,
    b: 1810.94,
    c: 244.485,
    t_min: 99.0,
    t_max: 374.0,
};

/// Saturation temperature of steam at an absolute pressure in kPa, K.
pub fn steam_temperature(p: f64) -> f64 {
    STEAM.temperature(p)
}

/// Latent heat of steam condensing at `t` kelvin, kJ/kg.
pub fn steam_latent_heat(t: f64) -> f64 {
    const TC: f64 = 647.1;
    if t >= TC {
        return 0.0;
    }
    40_660.0 / 18.015 * ((TC - t) / (TC - 373.15)).powf(0.38)
}

/// A steam level: a name and its gauge pressure in kPa.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SteamLevel {
    pub name: &'static str,
    /// kPa gauge
    pub gauge: f64,
}

impl SteamLevel {
    /// Absolute pressure, kPa.
    pub fn pressure(&self) -> f64 {
        self.gauge + ATMOSPHERE
    }

    /// Condensing temperature, K.
    pub fn temperature(&self) -> f64 {
        steam_temperature(self.pressure())
    }
}

/// The steam levels of a typical site.
pub const LEVELS: [SteamLevel; 3] = [
    SteamLevel {
        name: "low pressure steam",
        gauge: 350.0,
    },
    SteamLevel {
        name: "medium pressure steam",
        gauge: 1000.0,
    },
    SteamLevel {
        name: "high pressure steam",
        gauge: 4000.0,
    },
];

/// What the utilities are and what they cost.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Prices {
    /// Cooling water supply temperature and allowed rise, K.
    pub water_in: f64,
    pub water_rise: f64,
    /// Smallest temperature difference across the reboiler, K.
    pub approach: f64,
    /// Price of a tonne of steam and a cubic metre of cooling water.
    pub steam: f64,
    pub water: f64,
    /// Hours run in a year.
    pub hours: f64,
}

impl Default for Prices {
    fn default() -> Self {
        Prices {
            water_in: 303.15,
            water_rise: 10.0,
            approach: 10.0,
            steam: 25.0,
            water: 0.05,
            hours: 8000.0,
        }
    }
}

/// The utilities a column draws.
#[derive(Debug, Clone, PartialEq)]
pub struct Draw {
    /// Cooling water, m3/h.
    pub water: f64,
    /// The steam level used, or `None` when no level is hot enough.
    pub steam_level: Option<SteamLevel>,
    /// Steam, kg/h.
    pub steam: f64,
    /// Running cost over a year.
    pub cost: f64,
    /// Things to look at, in words.
    pub notes: Vec<String>,
}

/// The utilities for a column's duties.
pub fn draw(duties: &Duties, prices: Prices) -> Result<Draw> {
    if prices.water_rise <= 0.0 || prices.hours < 0.0 {
        return Err(Error::spec(
            "the water rise must be positive and the hours not negative",
        ));
    }
    let mut notes = Vec::new();
    // water at about 4.18 kJ/(kg K) and 995 kg/m3
    let water = duties.condenser / (4.18 * prices.water_rise) * 3600.0 / 995.0;
    if duties.t_condenser_out < prices.water_in + prices.approach {
        notes.push(format!(
            "the overhead condenses at {:.1} C, too cold for water at {:.1} C: it needs a refrigerant",
            duties.t_condenser_out - ZERO_CELSIUS,
            prices.water_in - ZERO_CELSIUS
        ));
    }
    let need = duties.t_reboiler + prices.approach;
    let level = LEVELS.iter().find(|l| l.temperature() >= need).copied();
    let steam = match level {
        Some(l) => duties.reboiler / steam_latent_heat(l.temperature()) * 3600.0,
        None => {
            notes.push(format!(
                "the bottoms boil at {:.1} C, past high pressure steam: use a fired heater or hot oil",
                duties.t_reboiler - ZERO_CELSIUS
            ));
            0.0
        }
    };
    let cost = prices.hours * (steam / 1000.0 * prices.steam + water * prices.water);
    Ok(Draw {
        water,
        steam_level: level,
        steam,
        cost,
        notes,
    })
}
