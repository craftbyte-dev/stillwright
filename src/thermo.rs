//! Enthalpies of liquid and vapour mixtures and the thermal condition of a feed.
//!
//! The reference state is each pure liquid at 25 C. A liquid is heated at its own heat
//! capacity; a vapour is the liquid heated to its temperature and then vaporised there, with
//! the heat of vaporisation scaled by Watson. Heats of mixing are neglected, which is the
//! usual footing for stage by stage energy balances on hydrocarbons and alcohols alike.

use crate::error::{Error, Result};
use crate::flash::{self, Phase};
use crate::numeric::{brent, normalise};
use crate::vle::Mixture;

/// The reference temperature, K.
pub const T_REF: f64 = 298.15;

/// Molar enthalpy of a liquid of composition `x` at `t` kelvin, kJ/kmol.
pub fn liquid(mix: &Mixture, x: &[f64], t: f64) -> f64 {
    mix.components
        .iter()
        .zip(x)
        .map(|(c, x)| x * c.cp_liquid * (t - T_REF))
        .sum()
}

/// Molar enthalpy of a vapour of composition `y` at `t` kelvin, kJ/kmol.
pub fn vapour(mix: &Mixture, y: &[f64], t: f64) -> f64 {
    mix.components
        .iter()
        .zip(y)
        .map(|(c, y)| y * (c.cp_liquid * (t - T_REF) + c.hvap_at(t)))
        .sum()
}

/// Molar enthalpy of feed `z` flashed at `t` and `p`, kJ/kmol of feed.
pub fn feed(mix: &Mixture, z: &[f64], t: f64, p: f64) -> Result<f64> {
    let f = flash::isothermal(mix, z, t, p)?;
    Ok(match f.phase {
        Phase::Liquid => liquid(mix, z, t),
        Phase::Vapour => vapour(mix, z, t),
        Phase::TwoPhase => {
            (1.0 - f.vapour_fraction) * liquid(mix, &f.x, t)
                + f.vapour_fraction * vapour(mix, &f.y, t)
        }
    })
}

/// How the thermal condition of a feed is given.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FeedState {
    /// The q value itself.
    Q(f64),
    /// Moles vaporised per mole of feed at the column pressure.
    VapourFraction(f64),
    /// A temperature in kelvin at the column pressure.
    Temperature(f64),
}

/// The q value of a feed: heat to vaporise a mole of it over the molar heat of vaporisation,
/// (H_dew - H_F) / (H_dew - H_bubble). One for a saturated liquid, zero for a saturated
/// vapour, above one for a subcooled liquid and below zero for a superheated vapour.
pub fn q_value(mix: &Mixture, z: &[f64], p: f64, state: FeedState) -> Result<f64> {
    let z = normalise(z)?;
    if let FeedState::Q(q) = state {
        return Ok(q);
    }
    if let FeedState::VapourFraction(beta) = state {
        if !(0.0..=1.0).contains(&beta) {
            return Err(Error::range(format!(
                "a vapour fraction of {beta} is outside 0 to 1"
            )));
        }
        return Ok(1.0 - beta);
    }
    let FeedState::Temperature(t) = state else {
        unreachable!()
    };
    let bubble = mix.bubble_t(&z, p)?;
    let dew = mix.dew_t(&z, p)?;
    let h_l = liquid(mix, &z, bubble.t);
    let h_v = vapour(mix, &z, dew.t);
    let h_f = feed(mix, &z, t, p)?;
    Ok((h_v - h_f) / (h_v - h_l))
}

/// Flash feed `z` adiabatically to `p` kPa, given its enthalpy `h` in kJ/kmol: the
/// temperature where the flashed mixture holds the same enthalpy, as across a valve.
pub fn adiabatic(mix: &Mixture, z: &[f64], h: f64, p: f64) -> Result<flash::Flash> {
    let z = normalise(z)?;
    let bubble = mix.bubble_t(&z, p)?.t;
    let dew = mix.dew_t(&z, p)?.t;
    let gap = |t: f64| feed(mix, &z, t, p).map(|v| v - h).unwrap_or(f64::NAN);
    // below the bubble point the liquid only warms, above the dew point the vapour only
    // heats, so look in a window wide enough for either before refusing
    let lo = bubble - 150.0;
    let hi = dew + 300.0;
    if gap(lo) > 0.0 || gap(hi) < 0.0 {
        return Err(Error::range(
            "the feed enthalpy lies outside anything this pressure can reach",
        ));
    }
    let t = brent("adiabatic flash", gap, lo, hi, 1e-8)?;
    flash::isothermal(mix, &z, t, p)
}
