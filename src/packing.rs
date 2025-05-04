//! Packed columns: a catalogue of packings, flooding by the generalised correlation and the
//! diameter that keeps a section a set fraction below it.
//!
//! The flooding curve is the usual fit through the Eckert chart in Leva's form,
//! ln Y = -3.7121 - 1.0371 ln X - 0.1501 (ln X)^2 - 0.007544 (ln X)^3, with X the flow
//! parameter and Y = (u^2 Fp / g)(rho_V / rho_water) f(rho_L) g(mu_L), where
//! f = -0.8787 + 2.6776 r - 0.6313 r^2 with r = rho_water / rho_L, and g = 0.96 mu_L^0.19.

use std::f64::consts::PI;

use crate::error::{Error, Result};
use crate::trays::Load;

/// Random dumped packing or structured sheet packing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Random,
    Structured,
}

/// One packing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Packing {
    pub name: &'static str,
    pub kind: Kind,
    /// Nominal size, m (random packings); crimp height for structured.
    pub size: f64,
    /// Packing factor, 1/m.
    pub fp: f64,
    /// Specific surface area, m2/m3.
    pub area: f64,
    /// Corrugation angle factor for structured packing: 1 for 45 degrees, 1.45 for 60.
    pub angle: f64,
}

const PER_FOOT: f64 = 1.0 / 0.3048;

/// A catalogue of common packings; packing factors from the vendor tables in 1/ft.
#[rustfmt::skip]
pub const CATALOGUE: &[Packing] = &[
    Packing { name: "metal pall rings 16 mm", kind: Kind::Random, size: 0.016, fp: 70.0 * PER_FOOT, area: 340.0, angle: 1.0 },
    Packing { name: "metal pall rings 25 mm", kind: Kind::Random, size: 0.025, fp: 48.0 * PER_FOOT, area: 207.0, angle: 1.0 },
    Packing { name: "metal pall rings 38 mm", kind: Kind::Random, size: 0.038, fp: 28.0 * PER_FOOT, area: 130.0, angle: 1.0 },
    Packing { name: "metal pall rings 50 mm", kind: Kind::Random, size: 0.050, fp: 20.0 * PER_FOOT, area: 102.0, angle: 1.0 },
    Packing { name: "ceramic raschig rings 25 mm", kind: Kind::Random, size: 0.025, fp: 155.0 * PER_FOOT, area: 190.0, angle: 1.0 },
    Packing { name: "ceramic raschig rings 50 mm", kind: Kind::Random, size: 0.050, fp: 65.0 * PER_FOOT, area: 92.0, angle: 1.0 },
    Packing { name: "ceramic saddles 25 mm", kind: Kind::Random, size: 0.025, fp: 92.0 * PER_FOOT, area: 256.0, angle: 1.0 },
    Packing { name: "ceramic saddles 50 mm", kind: Kind::Random, size: 0.050, fp: 40.0 * PER_FOOT, area: 118.0, angle: 1.0 },
    Packing { name: "metal saddle rings 25", kind: Kind::Random, size: 0.025, fp: 41.0 * PER_FOOT, area: 230.0, angle: 1.0 },
    Packing { name: "metal saddle rings 40", kind: Kind::Random, size: 0.040, fp: 24.0 * PER_FOOT, area: 150.0, angle: 1.0 },
    Packing { name: "metal saddle rings 50", kind: Kind::Random, size: 0.050, fp: 18.0 * PER_FOOT, area: 102.0, angle: 1.0 },
    Packing { name: "structured 250 m2/m3 at 45 degrees", kind: Kind::Structured, size: 0.012, fp: 20.0 * PER_FOOT, area: 250.0, angle: 1.0 },
    Packing { name: "structured 500 m2/m3 at 45 degrees", kind: Kind::Structured, size: 0.006, fp: 34.0 * PER_FOOT, area: 500.0, angle: 1.0 },
    Packing { name: "structured 250 m2/m3 at 60 degrees", kind: Kind::Structured, size: 0.012, fp: 15.0 * PER_FOOT, area: 250.0, angle: 1.45 },
];

/// Find a packing by a fragment of its name, as in "pall 25" or "250 m2/m3 at 45".
pub fn find(text: &str) -> Result<Packing> {
    let words: Vec<String> = text
        .to_ascii_lowercase()
        .split_whitespace()
        .map(|w| w.trim_end_matches("mm").to_string())
        .filter(|w| !w.is_empty())
        .collect();
    let matches: Vec<&Packing> = CATALOGUE
        .iter()
        .filter(|p| {
            let name = p.name.to_ascii_lowercase();
            let parts: Vec<&str> = name.split_whitespace().collect();
            words
                .iter()
                .all(|w| parts.iter().any(|part| part.starts_with(w.as_str())))
        })
        .collect();
    match matches.as_slice() {
        [one] => Ok(**one),
        [] => Err(Error::spec(format!("no packing matches {text:?}"))),
        many => Err(Error::spec(format!(
            "{text:?} matches {} packings: {}",
            many.len(),
            many.iter().map(|p| p.name).collect::<Vec<_>>().join(", ")
        ))),
    }
}

const G: f64 = 9.81;
const RHO_WATER: f64 = 998.0;

/// The flooding ordinate Y for a flow parameter X.
pub fn flood_ordinate(flv: f64) -> f64 {
    let l = flv.clamp(0.005, 5.0).ln();
    (-3.7121 - 1.0371 * l - 0.1501 * l * l - 0.007544 * l * l * l).exp()
}

/// The superficial vapour velocity at flood, m/s.
pub fn flood_velocity(load: &Load, packing: &Packing) -> f64 {
    let p = &load.props;
    let r = RHO_WATER / p.rho_l;
    let f = -0.8787 + 2.6776 * r - 0.6313 * r * r;
    let g = 0.96 * p.mu_l.powf(0.19);
    let y = flood_ordinate(load.flow_parameter());
    (y * G / (packing.fp * (p.rho_v / RHO_WATER) * f * g)).sqrt()
}

/// How a packed section was sized.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sizing {
    pub flow_parameter: f64,
    /// Superficial velocity at flood, m/s.
    pub u_flood: f64,
    /// m2
    pub area: f64,
    /// m
    pub diameter: f64,
}

/// Size a packed section to run at `flood_fraction` of flood.
pub fn size(load: &Load, packing: &Packing, flood_fraction: f64) -> Result<Sizing> {
    if !(flood_fraction > 0.0 && flood_fraction < 1.0) {
        return Err(Error::spec("design to a fraction of flood between 0 and 1"));
    }
    let u_flood = flood_velocity(load, packing);
    let area = load.vapour_volume() / (flood_fraction * u_flood);
    Ok(Sizing {
        flow_parameter: load.flow_parameter(),
        u_flood,
        area,
        diameter: (4.0 * area / PI).sqrt(),
    })
}

/// The fraction of flood a packed section runs at in a tower of the given diameter.
pub fn percent_flood(load: &Load, packing: &Packing, diameter: f64) -> f64 {
    let area = PI * diameter * diameter / 4.0;
    load.vapour_volume() / area / flood_velocity(load, packing)
}
