//! Pressure swing distillation: breaking a minimum boiling azeotrope that moves with pressure.
//!
//! The feed goes to one column, which strips the heavy component out as its bottoms and sends
//! a distillate just short of that pressure's azeotrope to a second column at the other
//! pressure. There the azeotrope lies at a leaner light fraction, so that same stream sits on
//! the far side of it: the light component leaves as the second column's bottoms and a
//! distillate near the second azeotrope goes back to the first. The balances fix how much
//! must go round; the further apart the two azeotropes, the less.

use crate::azeotrope::{self, Kind};
use crate::error::{Error, Result};
use crate::vle::Mixture;

/// The two column scheme and its flows, per unit of feed.
#[derive(Debug, Clone, PartialEq)]
pub struct Swing {
    /// Light fraction of the azeotrope at the first and second pressures.
    pub azeotrope_first: f64,
    pub azeotrope_second: f64,
    /// The first column's distillate and the recycled distillate of the second.
    pub xd_first: f64,
    pub xd_second: f64,
    /// Heavy product (first column bottoms) and light product (second column bottoms).
    pub heavy_product: f64,
    pub light_product: f64,
    /// The first column's distillate, which feeds the second column.
    pub transfer: f64,
    /// Distillate of the second column recycled to the first.
    pub recycle: f64,
    /// Which pressure each column runs at, kPa.
    pub p_first: f64,
    pub p_second: f64,
}

/// What the products must be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Products {
    /// Light fraction left in the heavy product.
    pub heavy: f64,
    /// Light fraction of the light product.
    pub light: f64,
    /// How far short of each azeotrope the distillates stop.
    pub margin: f64,
}

impl Default for Products {
    fn default() -> Self {
        Products {
            heavy: 0.001,
            light: 0.995,
            margin: 0.02,
        }
    }
}

fn azeotrope_at(mix: &Mixture, p: f64) -> Result<f64> {
    let found = azeotrope::find(mix, p)?;
    match found.as_slice() {
        [z] if z.kind == Kind::MinimumBoiling => Ok(z.x),
        [] => Err(Error::spec(format!(
            "there is no azeotrope at {p:.1} kPa to swing across"
        ))),
        _ => Err(Error::spec(format!(
            "pressure swing here needs a single minimum boiling azeotrope at {p:.1} kPa"
        ))),
    }
}

/// Lay out the scheme for feed fraction `zf` between pressures `a` and `b` in kPa; whichever
/// pressure puts the azeotrope richer in the light component takes the feed.
pub fn evaluate(mix: &Mixture, zf: f64, a: f64, b: f64, products: Products) -> Result<Swing> {
    let za = azeotrope_at(mix, a)?;
    let zb = azeotrope_at(mix, b)?;
    let (p_first, p_second, z1, z2) = if za >= zb {
        (a, b, za, zb)
    } else {
        (b, a, zb, za)
    };
    let m = products.margin;
    let xd1 = z1 - m;
    let xd2 = z2 + m;
    if xd1 - xd2 < 0.01 {
        return Err(Error::spec(format!(
            "the azeotrope moves only from {z2:.4} to {z1:.4}: too little to swing across"
        )));
    }
    if !(products.heavy < zf && zf < xd1) {
        return Err(Error::spec(
            "the feed must lie between the heavy product and the first column's distillate",
        ));
    }
    if !(xd1 < products.light && products.light < 1.0) {
        return Err(Error::spec(
            "the light product must be richer than both azeotropes",
        ));
    }
    // overall: the feed splits into the two products
    let light_product = (zf - products.heavy) / (products.light - products.heavy);
    let heavy_product = 1.0 - light_product;
    // second column: the transfer splits into the light product and the recycle
    let recycle = light_product * (products.light - xd1) / (xd1 - xd2);
    let transfer = recycle + light_product;
    Ok(Swing {
        azeotrope_first: z1,
        azeotrope_second: z2,
        xd_first: xd1,
        xd_second: xd2,
        heavy_product,
        light_product,
        transfer,
        recycle,
        p_first,
        p_second,
    })
}
