//! Writing a first column description from a list of components, for `stillwright new`.
//!
//! The keys are the pair of neighbours (in boiling order) that splits the feed most evenly,
//! the usual first guess for a sequence. The pressure is the one at which the distillate
//! would condense against cooling water at 30 C with a 10 K approach, never below one
//! atmosphere, rounded up to a tenth of a bar.

use crate::component;
use crate::error::{Error, Result};
use crate::numeric::normalise;
use crate::pressure;
use crate::units::ATMOSPHERE;
use crate::vle::Mixture;

/// What the template was built from and what it chose.
#[derive(Debug, Clone, PartialEq)]
pub struct Draft {
    pub names: Vec<String>,
    pub fractions: Vec<f64>,
    /// kmol/h
    pub flow: f64,
    pub light_key: String,
    pub heavy_key: String,
    /// kPa
    pub pressure: f64,
}

/// The neighbouring pair, in boiling order, that splits the feed most nearly in half;
/// returns their indices in the original order.
pub fn pick_keys(nbp: &[f64], z: &[f64]) -> (usize, usize) {
    let mut order: Vec<usize> = (0..nbp.len()).collect();
    order.sort_by(|&a, &b| nbp[a].total_cmp(&nbp[b]));
    let mut best = (order[0], order[1]);
    let mut gap = f64::INFINITY;
    let mut above = 0.0;
    for w in order.windows(2) {
        above += z[w[0]];
        let off = (above - 0.5).abs();
        if off < gap {
            gap = off;
            best = (w[0], w[1]);
        }
    }
    best
}

/// Build a draft for the named components.
pub fn draft(
    names: &[String],
    fractions: &[f64],
    flow: f64,
    keys: Option<(&str, &str)>,
) -> Result<Draft> {
    if names.len() < 2 {
        return Err(Error::spec("a column needs at least two components"));
    }
    if names.len() != fractions.len() {
        return Err(Error::spec("give one fraction per component"));
    }
    let refs: Vec<&str> = names.iter().map(String::as_str).collect();
    let comps = component::find_all(&refs)?;
    let z = normalise(fractions)?;
    let nbp: Vec<f64> = comps.iter().map(|c| c.normal_boiling_point()).collect();
    let (lk, hk) = match keys {
        Some((l, h)) => {
            let at = |n: &str| -> Result<usize> {
                let c = component::find(n)?;
                comps
                    .iter()
                    .position(|x| x.name == c.name)
                    .ok_or_else(|| Error::spec(format!("the key {} is not in the list", c.name)))
            };
            (at(l)?, at(h)?)
        }
        None => pick_keys(&nbp, &z),
    };
    let mix = Mixture::with_builtin(comps.clone());
    // the distillate: everything lighter than the heavy key, most of it the light key
    let xd: Vec<f64> = (0..comps.len())
        .map(|i| if nbp[i] <= nbp[lk] { z[i] } else { 0.0 })
        .collect();
    let xd = normalise(&xd)?;
    let p = pressure::condensing_pressure(&mix, &xd, 273.15 + 40.0)?;
    let p = (p.max(ATMOSPHERE) / 10.0).ceil() * 10.0;
    Ok(Draft {
        names: comps.iter().map(|c| c.name.clone()).collect(),
        fractions: z,
        flow,
        light_key: comps[lk].name.clone(),
        heavy_key: comps[hk].name.clone(),
        pressure: p,
    })
}

impl Draft {
    /// The column description as TOML.
    pub fn toml(&self) -> String {
        let quoted: Vec<String> = self.names.iter().map(|n| format!("{n:?}")).collect();
        let fractions: Vec<String> = self.fractions.iter().map(|f| format!("{f:.4}")).collect();
        format!(
            "name = \"{} and {} splitter\"\n\
             # the pressure condenses the distillate against cooling water at 30 C\n\
             pressure = \"{} kPa\"\n\n\
             [feed]\n\
             flow = \"{} kmol/h\"\n\
             components = [{}]\n\
             fractions = [{}]\n\
             q = 1.0\n\n\
             [column]\n\
             light_key = {:?}\n\
             heavy_key = {:?}\n\
             light_recovery = 0.99\n\
             heavy_recovery = 0.99\n\
             reflux = \"1.3x\"\n",
            self.light_key,
            self.heavy_key,
            self.pressure,
            self.flow,
            quoted.join(", "),
            fractions.join(", "),
            self.light_key,
            self.heavy_key
        )
    }
}
