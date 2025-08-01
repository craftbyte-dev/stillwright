//! Quantities as people write them, read into the units the calculations use.
//!
//! Inside the crate a temperature is in kelvin, a pressure in kPa (absolute), a molar flow in
//! kmol/h, a length in metres and a heat duty in kW. Every reader accepts a number followed by
//! a unit, with or without a space between them.

use crate::error::{Error, Result};

/// Absolute zero on the Celsius scale.
pub const ZERO_CELSIUS: f64 = 273.15;
/// One standard atmosphere in kPa.
pub const ATMOSPHERE: f64 = 101.325;
/// One pound per square inch in kPa.
pub const PSI: f64 = 6.894_757;
/// One pound mole in kmol.
pub const LBMOL: f64 = 0.453_592_37;
/// One foot in metres.
pub const FOOT: f64 = 0.3048;
/// One British thermal unit per hour in kW.
pub const BTU_PER_HOUR: f64 = 2.930_711e-4;
/// The gas constant in kJ/(kmol K).
pub const GAS_CONSTANT: f64 = 8.314_462;

/// Split "80 C" or "80C" into the number and the unit text.
pub fn split_quantity(text: &str) -> Option<(f64, &str)> {
    let t = text.trim();
    let end = t
        .char_indices()
        .find(|&(i, c)| {
            !(c.is_ascii_digit()
                || c == '.'
                || ((c == '-' || c == '+')
                    && (i == 0 || matches!(t.as_bytes()[i - 1], b'e' | b'E')))
                || ((c == 'e' || c == 'E') && i > 0 && t.as_bytes()[i - 1].is_ascii_digit()))
        })
        .map(|(i, _)| i)
        .unwrap_or(t.len());
    let (num, unit) = t.split_at(end);
    let value: f64 = num.parse().ok()?;
    value.is_finite().then_some((value, unit.trim()))
}

fn read<'a>(what: &'static str, text: &'a str) -> Result<(f64, &'a str)> {
    split_quantity(text).ok_or_else(|| Error::Parse {
        what,
        text: text.to_string(),
    })
}

fn unknown(what: &'static str, unit: &str) -> Error {
    Error::Unit {
        what,
        unit: unit.to_string(),
    }
}

/// A temperature in kelvin from "80 C", "353.15 K", "176 F" or "636 R".
pub fn temperature(text: &str) -> Result<f64> {
    let (v, unit) = read("a temperature", text)?;
    let kelvin = match unit.to_ascii_lowercase().as_str() {
        "c" | "degc" => v + ZERO_CELSIUS,
        "k" => v,
        "f" | "degf" => (v - 32.0) / 1.8 + ZERO_CELSIUS,
        "r" | "degr" => v / 1.8,
        _ => return Err(unknown("a temperature", unit)),
    };
    if kelvin <= 0.0 {
        return Err(Error::range(format!("{text} is at or below absolute zero")));
    }
    Ok(kelvin)
}

/// An absolute pressure in kPa. Gauge units (barg, psig) add one atmosphere.
pub fn pressure(text: &str) -> Result<f64> {
    let (v, unit) = read("a pressure", text)?;
    let kpa = match unit.to_ascii_lowercase().as_str() {
        "kpa" | "kpaa" => v,
        "pa" => v / 1000.0,
        "mpa" => v * 1000.0,
        "bar" | "bara" => v * 100.0,
        "mbar" => v / 10.0,
        "barg" => v * 100.0 + ATMOSPHERE,
        "atm" => v * ATMOSPHERE,
        "mmhg" | "torr" => v * ATMOSPHERE / 760.0,
        "psi" | "psia" => v * PSI,
        "psig" => v * PSI + ATMOSPHERE,
        "kpag" => v + ATMOSPHERE,
        _ => return Err(unknown("a pressure", unit)),
    };
    if kpa <= 0.0 {
        return Err(Error::range(format!(
            "{text} is not above a perfect vacuum"
        )));
    }
    Ok(kpa)
}

/// A pressure difference in kPa, such as a drop across a tray: zero is allowed and gauge
/// units mean nothing here.
pub fn pressure_difference(text: &str) -> Result<f64> {
    let (v, unit) = read("a pressure difference", text)?;
    let kpa = match unit.to_ascii_lowercase().as_str() {
        "kpa" => v,
        "pa" => v / 1000.0,
        "bar" => v * 100.0,
        "mbar" => v / 10.0,
        "psi" => v * PSI,
        "mmhg" | "torr" => v * ATMOSPHERE / 760.0,
        "mmh2o" | "mmwc" => v * 9.806_65e-3,
        "inh2o" | "inwc" => v * 0.249_089,
        _ => return Err(unknown("a pressure difference", unit)),
    };
    if kpa < 0.0 {
        return Err(Error::range(format!(
            "{text} is a negative pressure difference"
        )));
    }
    Ok(kpa)
}

/// A molar flow in kmol/h.
pub fn molar_flow(text: &str) -> Result<f64> {
    let (v, unit) = read("a molar flow", text)?;
    let kmol_h = match unit.to_ascii_lowercase().as_str() {
        "kmol/h" | "kmol/hr" => v,
        "kmol/s" => v * 3600.0,
        "mol/s" => v * 3.6,
        "mol/h" => v / 1000.0,
        "lbmol/h" | "lbmol/hr" => v * LBMOL,
        _ => return Err(unknown("a molar flow", unit)),
    };
    if kmol_h < 0.0 {
        return Err(Error::range(format!("{text} is a negative flow")));
    }
    Ok(kmol_h)
}

/// An amount of substance in kmol.
pub fn amount(text: &str) -> Result<f64> {
    let (v, unit) = read("an amount", text)?;
    let kmol = match unit.to_ascii_lowercase().as_str() {
        "kmol" => v,
        "mol" => v / 1000.0,
        "lbmol" => v * LBMOL,
        _ => return Err(unknown("an amount", unit)),
    };
    if kmol < 0.0 {
        return Err(Error::range(format!("{text} is a negative amount")));
    }
    Ok(kmol)
}

/// A length in metres.
pub fn length(text: &str) -> Result<f64> {
    let (v, unit) = read("a length", text)?;
    let m = match unit.to_ascii_lowercase().as_str() {
        "m" => v,
        "mm" => v / 1000.0,
        "cm" => v / 100.0,
        "ft" => v * FOOT,
        "in" => v * FOOT / 12.0,
        _ => return Err(unknown("a length", unit)),
    };
    if m < 0.0 {
        return Err(Error::range(format!("{text} is a negative length")));
    }
    Ok(m)
}

/// A heat duty in kW.
pub fn duty(text: &str) -> Result<f64> {
    let (v, unit) = read("a heat duty", text)?;
    let kw = match unit.to_ascii_lowercase().as_str() {
        "kw" => v,
        "w" => v / 1000.0,
        "mw" => v * 1000.0,
        "btu/h" | "btu/hr" => v * BTU_PER_HOUR,
        "mmbtu/h" | "mmbtu/hr" => v * 1e6 * BTU_PER_HOUR,
        _ => return Err(unknown("a heat duty", unit)),
    };
    Ok(kw)
}

/// The kinds of quantity the convert command understands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Temperature,
    Pressure,
    MolarFlow,
    Length,
    Duty,
}

impl Kind {
    /// Guess the kind from a unit written by itself, as in "convert 80C F".
    pub fn of_unit(unit: &str) -> Option<Kind> {
        let probe = format!("1 {unit}");
        if temperature(&probe).is_ok() {
            Some(Kind::Temperature)
        } else if pressure(&probe).is_ok() {
            Some(Kind::Pressure)
        } else if molar_flow(&probe).is_ok() {
            Some(Kind::MolarFlow)
        } else if length(&probe).is_ok() {
            Some(Kind::Length)
        } else if duty(&probe).is_ok() {
            Some(Kind::Duty)
        } else {
            None
        }
    }

    fn read(self, text: &str) -> Result<f64> {
        match self {
            Kind::Temperature => temperature(text),
            Kind::Pressure => pressure(text),
            Kind::MolarFlow => molar_flow(text),
            Kind::Length => length(text),
            Kind::Duty => duty(text),
        }
    }
}

/// Convert a written quantity into another unit of the same kind.
///
/// Works by reading one unit of the target and dividing, which is exact for every unit here
/// except the offset scales (Celsius, Fahrenheit and the gauge pressures); those are handled
/// by reading two points of the target scale.
pub fn convert(text: &str, target: &str) -> Result<f64> {
    let kind = Kind::of_unit(target).ok_or_else(|| unknown("a conversion", target))?;
    let base = kind.read(text)?;
    let unit_of = |v: f64| kind.read(&format!("{v} {target}"));
    let (zero, one) = match kind {
        Kind::Temperature => (unit_of(1000.0)?, unit_of(1001.0)?),
        _ => (unit_of(0.0).unwrap_or(0.0), unit_of(1.0)?),
    };
    let (origin, step) = match kind {
        Kind::Temperature => (zero - 1000.0 * (one - zero), one - zero),
        _ => (zero, one - zero),
    };
    Ok((base - origin) / step)
}

/// The units a report is written in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum System {
    /// Celsius, kPa, kmol/h, kW and metres.
    #[default]
    Si,
    /// Fahrenheit, psia, lbmol/h, MMBtu/h and feet.
    Us,
}

/// Six significant figures without trailing zeros, as the reports print them.
fn figures(v: f64) -> String {
    crate::cli::tidy(v)
}

impl System {
    /// A temperature given in kelvin, to `places` decimals.
    pub fn temperature(self, k: f64, places: usize) -> String {
        match self {
            System::Si => format!("{:.places$} C", k - ZERO_CELSIUS),
            System::Us => format!("{:.places$} F", (k - ZERO_CELSIUS) * 1.8 + 32.0),
        }
    }

    /// An absolute pressure given in kPa.
    pub fn pressure(self, kpa: f64) -> String {
        match self {
            System::Si => format!("{} kPa", figures(kpa)),
            System::Us => format!("{} psia", figures((kpa / PSI * 100.0).round() / 100.0)),
        }
    }

    /// A pressure difference given in Pa.
    pub fn pressure_drop(self, pa: f64) -> String {
        match self {
            System::Si => format!("{:.1} kPa", pa / 1000.0),
            System::Us => format!("{:.2} psi", pa / 1000.0 / PSI),
        }
    }

    /// A molar flow given in kmol/h, as a number in this system.
    pub fn flow_value(self, kmol_h: f64) -> f64 {
        match self {
            System::Si => kmol_h,
            System::Us => kmol_h / LBMOL,
        }
    }

    /// The molar flow unit of this system.
    pub fn flow_unit(self) -> &'static str {
        match self {
            System::Si => "kmol/h",
            System::Us => "lbmol/h",
        }
    }

    /// A molar flow given in kmol/h.
    pub fn flow(self, kmol_h: f64) -> String {
        format!("{} {}", figures(self.flow_value(kmol_h)), self.flow_unit())
    }

    /// A heat duty given in kW.
    pub fn duty(self, kw: f64) -> String {
        match self {
            System::Si => format!("{} kW", figures(kw.round())),
            System::Us => format!("{:.3} MMBtu/h", kw / BTU_PER_HOUR / 1e6),
        }
    }

    /// A length given in metres.
    pub fn length(self, m: f64) -> String {
        match self {
            System::Si => format!("{} m", figures((m * 100.0).round() / 100.0)),
            System::Us => format!("{} ft", figures((m / FOOT * 100.0).round() / 100.0)),
        }
    }

    /// A volumetric water flow given in m3/h.
    pub fn water(self, m3_h: f64) -> String {
        match self {
            System::Si => format!("{} m3/h", figures((m3_h * 10.0).round() / 10.0)),
            System::Us => format!("{} gpm", figures((m3_h * 4.402_868).round())),
        }
    }

    /// A mass flow given in kg/h.
    pub fn mass_flow(self, kg_h: f64) -> String {
        match self {
            System::Si => format!("{} kg/h", figures(kg_h.round())),
            System::Us => format!("{} lb/h", figures((kg_h / 0.453_592_37).round())),
        }
    }
}
