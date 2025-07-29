//! Column descriptions read from TOML files.
//!
//! ```toml
//! name = "Benzene toluene splitter"
//! pressure = "1.2 bar"
//!
//! [feed]
//! flow = "250 kmol/h"
//! components = ["benzene", "toluene"]
//! fractions = [0.44, 0.56]
//! temperature = "85 C"        # or q = 1.0, or vapour_fraction = 0.2
//!
//! [column]
//! light_key = "benzene"
//! heavy_key = "toluene"
//! light_recovery = 0.99
//! heavy_recovery = 0.99
//! reflux = "1.3x"             # a ratio, or a multiple of the minimum
//!
//! [model]                     # optional: the built in pair, else ideal
//! kind = "van laar"
//! a12 = 1.68
//! a21 = 0.92
//! ```

use std::path::Path;

use serde::Deserialize;

use crate::activity::Activity;
use crate::component;
use crate::error::{Error, Result};
use crate::shortcut::Keys;
use crate::thermo::{self, FeedState};
use crate::units;
use crate::utilities::Prices;
use crate::vle::Mixture;

/// How a reflux ratio was asked for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Reflux {
    /// L/D itself.
    Ratio(f64),
    /// A multiple of the minimum.
    TimesMinimum(f64),
}

impl Reflux {
    /// The working ratio given the minimum.
    pub fn resolve(self, minimum: f64) -> f64 {
        match self {
            Reflux::Ratio(r) => r,
            Reflux::TimesMinimum(k) => k * minimum,
        }
    }
}

/// Read "2.5" as a ratio and "1.3x" as a multiple of the minimum.
pub fn parse_reflux(text: &str) -> Result<Reflux> {
    let t = text.trim();
    let bad = || Error::Parse {
        what: "a reflux ratio",
        text: text.to_string(),
    };
    let (num, times) = match t.strip_suffix(['x', 'X']) {
        Some(n) => (n.trim(), true),
        None => (t, false),
    };
    let v: f64 = num.parse().map_err(|_| bad())?;
    if !(v.is_finite() && v > 0.0) {
        return Err(bad());
    }
    Ok(if times {
        Reflux::TimesMinimum(v)
    } else {
        Reflux::Ratio(v)
    })
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FileSpec {
    name: Option<String>,
    pressure: String,
    feed: FeedSpec,
    column: ColumnSpec,
    model: Option<ModelSpec>,
    trays: Option<TraysSpec>,
    packing: Option<PackingSpec>,
    utilities: Option<SiteSpec>,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct TraysSpec {
    spacing: Option<String>,
    flood: Option<f64>,
    system_factor: Option<f64>,
    turndown: Option<f64>,
    weir: Option<String>,
    hole: Option<String>,
    open: Option<f64>,
    efficiency: Option<f64>,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct PackingSpec {
    name: Option<String>,
    flood: Option<f64>,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct SiteSpec {
    water_in: Option<String>,
    water_rise: Option<f64>,
    steam_price: Option<f64>,
    water_price: Option<f64>,
    power_price: Option<f64>,
    hours: Option<f64>,
}

/// How the trays are laid out and how hard they are run.
#[derive(Debug, Clone, PartialEq)]
pub struct TraySettings {
    /// m
    pub spacing: f64,
    /// Fraction of flood to design to.
    pub flood: f64,
    pub system_factor: f64,
    /// Share of the design loads the trays must handle without weeping.
    pub turndown: f64,
    /// Weir height and hole diameter, m.
    pub weir: f64,
    pub hole: f64,
    /// Hole share of the active area; chosen to stop weeping when `None`.
    pub open: Option<f64>,
    /// Overall efficiency; O'Connell's when `None`.
    pub efficiency: Option<f64>,
}

impl Default for TraySettings {
    fn default() -> Self {
        TraySettings {
            spacing: 0.6,
            flood: 0.8,
            system_factor: 1.0,
            turndown: 0.7,
            weir: 0.05,
            hole: 0.005,
            open: None,
            efficiency: None,
        }
    }
}

/// Which packing a packed design uses and how hard it is run.
#[derive(Debug, Clone, PartialEq)]
pub struct PackingSettings {
    pub name: String,
    pub flood: f64,
}

impl Default for PackingSettings {
    fn default() -> Self {
        PackingSettings {
            name: "pall 38".to_string(),
            flood: 0.7,
        }
    }
}

/// The site's utilities and prices.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Site {
    pub prices: Prices,
    /// Price of a kilowatt hour.
    pub power_price: f64,
}

impl Default for Site {
    fn default() -> Self {
        Site {
            prices: Prices::default(),
            power_price: 0.10,
        }
    }
}

fn tray_settings(t: Option<TraysSpec>) -> Result<TraySettings> {
    let t = t.unwrap_or_default();
    let d = TraySettings::default();
    let length = |v: Option<String>, fallback: f64| -> Result<f64> {
        v.map(|s| units::length(&s))
            .transpose()
            .map(|v| v.unwrap_or(fallback))
    };
    Ok(TraySettings {
        spacing: length(t.spacing, d.spacing)?,
        flood: t.flood.unwrap_or(d.flood),
        system_factor: t.system_factor.unwrap_or(d.system_factor),
        turndown: t.turndown.unwrap_or(d.turndown),
        weir: length(t.weir, d.weir)?,
        hole: length(t.hole, d.hole)?,
        open: t.open,
        efficiency: t.efficiency,
    })
}

fn site(s: Option<SiteSpec>) -> Result<Site> {
    let s = s.unwrap_or_default();
    let d = Site::default();
    Ok(Site {
        prices: Prices {
            water_in: s
                .water_in
                .map(|t| units::temperature(&t))
                .transpose()?
                .unwrap_or(d.prices.water_in),
            water_rise: s.water_rise.unwrap_or(d.prices.water_rise),
            steam: s.steam_price.unwrap_or(d.prices.steam),
            water: s.water_price.unwrap_or(d.prices.water),
            hours: s.hours.unwrap_or(d.prices.hours),
            ..d.prices
        },
        power_price: s.power_price.unwrap_or(d.power_price),
    })
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FeedSpec {
    flow: Option<String>,
    components: Vec<String>,
    fractions: Option<Vec<f64>>,
    /// Component flows in kmol/h, instead of a total flow and fractions.
    flows: Option<Vec<f64>>,
    temperature: Option<String>,
    q: Option<f64>,
    vapour_fraction: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ColumnSpec {
    light_key: String,
    heavy_key: String,
    light_recovery: f64,
    heavy_recovery: Option<f64>,
    reflux: Option<String>,
    murphree: Option<f64>,
    condenser: Option<String>,
    stripping: Option<String>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum Matrix {
    Scalar(f64),
    Full(Vec<Vec<f64>>),
}

impl Matrix {
    fn square(&self, n: usize) -> Vec<Vec<f64>> {
        match self {
            Matrix::Scalar(v) => (0..n)
                .map(|i| (0..n).map(|j| if i == j { 0.0 } else { *v }).collect())
                .collect(),
            Matrix::Full(m) => m.clone(),
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ModelSpec {
    kind: String,
    a12: Option<f64>,
    a21: Option<f64>,
    a: Option<Vec<Vec<f64>>>,
    b: Option<Vec<Vec<f64>>>,
    alpha: Option<Matrix>,
}

/// A column description with every quantity read into internal units.
#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    pub name: String,
    pub mix: Mixture,
    /// Component feed flows, kmol/h.
    pub feed: Vec<f64>,
    pub feed_state: FeedState,
    /// Top pressure, kPa.
    pub p: f64,
    pub keys: Keys,
    pub reflux: Reflux,
    pub murphree: f64,
    /// True when the distillate leaves the condenser as vapour.
    pub partial_condenser: bool,
    /// True when live steam strips the column instead of a reboiler.
    pub open_steam: bool,
    pub trays: TraySettings,
    pub packing: PackingSettings,
    pub site: Site,
}

impl Column {
    /// Total feed, kmol/h.
    pub fn total_feed(&self) -> f64 {
        self.feed.iter().sum()
    }

    /// Feed mole fractions.
    pub fn z(&self) -> Vec<f64> {
        let t = self.total_feed();
        self.feed.iter().map(|f| f / t).collect()
    }

    /// The feed q value at the column pressure.
    pub fn q(&self) -> Result<f64> {
        thermo::q_value(&self.mix, &self.z(), self.p, self.feed_state)
    }
}

fn model(spec: Option<&ModelSpec>, n: usize) -> Result<Option<Activity>> {
    let Some(m) = spec else { return Ok(None) };
    let need = |v: Option<f64>, name: &str| {
        v.ok_or_else(|| Error::spec(format!("the {} model needs {name}", m.kind)))
    };
    let kind = m.kind.to_ascii_lowercase().replace(['-', '_'], " ");
    let activity = match kind.as_str() {
        "builtin" | "built in" => return Ok(None),
        "ideal" | "raoult" => Activity::Ideal,
        "margules" => Activity::Margules {
            a12: need(m.a12, "a12")?,
            a21: need(m.a21, "a21")?,
        },
        "van laar" | "vanlaar" => Activity::VanLaar {
            a12: need(m.a12, "a12")?,
            a21: need(m.a21, "a21")?,
        },
        "wilson" => Activity::Wilson {
            a: m.a
                .clone()
                .ok_or_else(|| Error::spec("the Wilson model needs a, a square table in kelvin"))?,
        },
        "nrtl" => Activity::Nrtl {
            b: m.b
                .clone()
                .ok_or_else(|| Error::spec("the NRTL model needs b, a square table in kelvin"))?,
            alpha: m.alpha.as_ref().unwrap_or(&Matrix::Scalar(0.3)).square(n),
        },
        other => {
            return Err(Error::spec(format!(
                "unknown model kind {other:?}; use ideal, margules, van laar, wilson or nrtl"
            )))
        }
    };
    activity.validate(n)?;
    Ok(Some(activity))
}

/// The feed as written: the amounts, what they are called, and the total flow when it is
/// given apart from them.
fn feed_amounts(feed: &FeedSpec) -> Result<(Vec<f64>, &'static str, Option<f64>)> {
    match (&feed.flow, &feed.fractions, &feed.flows) {
        (Some(flow), Some(fractions), None) => Ok((
            fractions.clone(),
            "fractions",
            Some(units::molar_flow(flow)?),
        )),
        (None, None, Some(flows)) => {
            if flows.iter().any(|f| !(f.is_finite() && *f >= 0.0)) {
                return Err(Error::spec("a component flow in the feed is negative"));
            }
            Ok((flows.clone(), "flows", None))
        }
        (_, _, Some(_)) => Err(Error::spec(
            "give the feed either flows, or a flow with fractions, not both",
        )),
        (None, _, None) => Err(Error::spec(
            "the feed needs a flow with its fractions, or a flow for each component",
        )),
        (Some(_), None, None) => Err(Error::spec("the feed flow needs fractions to go with it")),
    }
}

/// Read a column description from TOML text.
pub fn parse(text: &str) -> Result<Column> {
    let f: FileSpec = toml::from_str(text).map_err(|e| Error::spec(e.message().to_string()))?;
    let names: Vec<&str> = f.feed.components.iter().map(String::as_str).collect();
    if names.len() < 2 {
        return Err(Error::spec("the feed needs at least two components"));
    }
    let (amounts, what, total) = feed_amounts(&f.feed)?;
    if names.len() != amounts.len() {
        return Err(Error::spec(format!(
            "{} components but {} {what} in the feed",
            names.len(),
            amounts.len()
        )));
    }
    let comps = component::find_all(&names)?;
    let n = comps.len();
    let mix = match model(f.model.as_ref(), n)? {
        Some(a) => Mixture::new(comps, a)?,
        None => Mixture::with_builtin(comps),
    };
    let z = crate::numeric::normalise(&amounts)?;
    let total = match total {
        Some(t) => t,
        None => amounts.iter().sum(),
    };
    if total <= 0.0 {
        return Err(Error::spec("the feed flow must be above zero"));
    }
    let given = [
        f.feed.temperature.is_some(),
        f.feed.q.is_some(),
        f.feed.vapour_fraction.is_some(),
    ];
    if given.iter().filter(|g| **g).count() > 1 {
        return Err(Error::spec(
            "give the feed one of temperature, q or vapour_fraction, not several",
        ));
    }
    let feed_state = if let Some(t) = &f.feed.temperature {
        FeedState::Temperature(units::temperature(t)?)
    } else if let Some(q) = f.feed.q {
        FeedState::Q(q)
    } else if let Some(v) = f.feed.vapour_fraction {
        FeedState::VapourFraction(v)
    } else {
        FeedState::Q(1.0)
    };
    let key = |name: &str| -> Result<usize> {
        let c = component::find(name)?;
        mix.index(&c.name)
            .ok_or_else(|| Error::spec(format!("the key {} is not in the feed", c.name)))
    };
    let keys = Keys {
        light: key(&f.column.light_key)?,
        heavy: key(&f.column.heavy_key)?,
        light_recovery: f.column.light_recovery,
        heavy_recovery: f.column.heavy_recovery.unwrap_or(f.column.light_recovery),
    };
    keys.validate(n)?;
    let murphree = f.column.murphree.unwrap_or(1.0);
    if !(murphree > 0.0 && murphree <= 1.0) {
        return Err(Error::spec(
            "a Murphree efficiency lies above 0 and at most 1",
        ));
    }
    Ok(Column {
        name: f.name.unwrap_or_else(|| "column".to_string()),
        feed: z.iter().map(|z| z * total).collect(),
        feed_state,
        p: units::pressure(&f.pressure)?,
        keys,
        reflux: parse_reflux(f.column.reflux.as_deref().unwrap_or("1.3x"))?,
        murphree,
        mix,
        partial_condenser: match f
            .column
            .condenser
            .as_deref()
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            None | Some("total") => false,
            Some("partial") => true,
            Some(other) => {
                return Err(Error::spec(format!(
                    "a condenser is total or partial, not {other:?}"
                )))
            }
        },
        open_steam: match f
            .column
            .stripping
            .as_deref()
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            None | Some("reboiler") => false,
            Some("steam") => {
                if names.len() != 2 {
                    return Err(Error::spec(
                        "live steam stripping is worked for binaries only",
                    ));
                }
                true
            }
            Some(other) => {
                return Err(Error::spec(format!(
                    "a column is stripped by a reboiler or by steam, not {other:?}"
                )))
            }
        },
        trays: tray_settings(f.trays)?,
        packing: {
            let p = f.packing.unwrap_or_default();
            let d = PackingSettings::default();
            PackingSettings {
                name: p.name.unwrap_or(d.name),
                flood: p.flood.unwrap_or(d.flood),
            }
        },
        site: site(f.utilities)?,
    })
}

/// Read a column description from a file.
pub fn load(path: &Path) -> Result<Column> {
    let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    parse(&text).map_err(|e| match e {
        Error::Spec(m) => Error::Spec(format!("{}: {m}", path.display())),
        other => other,
    })
}
