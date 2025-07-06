//! Condenser and reboiler duties by an overall energy balance.
//!
//! The column has a total condenser: the top vapour (the distillate composition at its dew
//! point) is condensed to liquid at its bubble point. The reboiler duty closes the balance
//! around the whole column, so it carries the feed's thermal condition and the sensible heat
//! of both products.

use serde::Serialize;

use crate::error::{Error, Result};
use crate::thermo;
use crate::vle::Mixture;

/// One product or feed stream: total flow and mole fractions.
#[derive(Debug, Clone, PartialEq)]
pub struct Stream {
    /// kmol/h
    pub flow: f64,
    pub z: Vec<f64>,
}

impl Stream {
    /// A stream from component flows in kmol/h.
    pub fn from_flows(flows: &[f64]) -> Self {
        let flow: f64 = flows.iter().sum();
        let z = if flow > 0.0 {
            flows.iter().map(|f| f / flow).collect()
        } else {
            vec![0.0; flows.len()]
        };
        Stream { flow, z }
    }
}

/// Heat duties and the temperatures they are delivered at.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Duties {
    /// Heat removed in the condenser, kW.
    pub condenser: f64,
    /// Heat added in the reboiler, kW.
    pub reboiler: f64,
    /// Condensing range of the top vapour: dew point down to bubble point, K.
    pub t_condenser_in: f64,
    pub t_condenser_out: f64,
    /// Boiling temperature of the bottoms, K.
    pub t_reboiler: f64,
}

/// Duties of a column with a partial condenser at `p` kPa: the distillate leaves as vapour at
/// its dew point and only the reflux is condensed, in equilibrium with it.
pub fn duties_partial(
    mix: &Mixture,
    feed: &Stream,
    q: f64,
    distillate: &Stream,
    bottoms: &Stream,
    reflux: f64,
    p: f64,
) -> Result<Duties> {
    if reflux < 0.0 || !reflux.is_finite() {
        return Err(Error::spec(
            "the reflux ratio must be a non negative number",
        ));
    }
    let drum = mix.dew_t(&distillate.z, p)?;
    let l = reflux * distillate.flow;
    let v = l + distillate.flow;
    // the top tray's vapour carries both the reflux liquid and the vapour product
    let y1: Vec<f64> = drum
        .x
        .iter()
        .zip(&distillate.z)
        .map(|(x, y)| (l * x + distillate.flow * y) / v)
        .collect();
    let top = mix.dew_t(&y1, p)?;
    let h_in = thermo::vapour(mix, &y1, top.t);
    let h_d = thermo::vapour(mix, &distillate.z, drum.t);
    let h_reflux = thermo::liquid(mix, &drum.x, drum.t);
    let condenser = (v * h_in - distillate.flow * h_d - l * h_reflux) / 3600.0;
    let bottom = mix.bubble_t(&bottoms.z, p)?;
    let h_b = thermo::liquid(mix, &bottoms.z, bottom.t);
    let feed_bubble = mix.bubble_t(&feed.z, p)?;
    let feed_dew = mix.dew_t(&feed.z, p)?;
    let h_l = thermo::liquid(mix, &feed.z, feed_bubble.t);
    let h_v = thermo::vapour(mix, &feed.z, feed_dew.t);
    let h_f = h_v - q * (h_v - h_l);
    let reboiler =
        condenser + (distillate.flow * h_d + bottoms.flow * h_b - feed.flow * h_f) / 3600.0;
    Ok(Duties {
        condenser,
        reboiler,
        t_condenser_in: top.t,
        t_condenser_out: drum.t,
        t_reboiler: bottom.t,
    })
}

/// Duties of a column with a total condenser at `p` kPa.
pub fn duties(
    mix: &Mixture,
    feed: &Stream,
    q: f64,
    distillate: &Stream,
    bottoms: &Stream,
    reflux: f64,
    p: f64,
) -> Result<Duties> {
    if reflux < 0.0 || !reflux.is_finite() {
        return Err(Error::spec(
            "the reflux ratio must be a non negative number",
        ));
    }
    let top_dew = mix.dew_t(&distillate.z, p)?;
    let top_bubble = mix.bubble_t(&distillate.z, p)?;
    let bottom = mix.bubble_t(&bottoms.z, p)?;
    let h_vapour_top = thermo::vapour(mix, &distillate.z, top_dew.t);
    let h_d = thermo::liquid(mix, &distillate.z, top_bubble.t);
    let h_b = thermo::liquid(mix, &bottoms.z, bottom.t);
    let v_top = (reflux + 1.0) * distillate.flow;
    let condenser = v_top * (h_vapour_top - h_d) / 3600.0;
    // the feed enthalpy from its q value between saturated liquid and vapour
    let feed_bubble = mix.bubble_t(&feed.z, p)?;
    let feed_dew = mix.dew_t(&feed.z, p)?;
    let h_l = thermo::liquid(mix, &feed.z, feed_bubble.t);
    let h_v = thermo::vapour(mix, &feed.z, feed_dew.t);
    let h_f = h_v - q * (h_v - h_l);
    let reboiler =
        condenser + (distillate.flow * h_d + bottoms.flow * h_b - feed.flow * h_f) / 3600.0;
    Ok(Duties {
        condenser,
        reboiler,
        t_condenser_in: top_dew.t,
        t_condenser_out: top_bubble.t,
        t_reboiler: bottom.t,
    })
}
