//! Trays against packing for one column: the size of the shell each needs and the pressure
//! each loses, the two things that usually decide between them.

use crate::cost::{self, Rates};
use crate::design::Summary;
use crate::efficiency::{self, Allowances};
use crate::error::Result;
use crate::packing;
use crate::spec::Column;
use crate::trays;

/// One way of fitting out the column.
#[derive(Debug, Clone, PartialEq)]
pub struct Fitting {
    pub name: String,
    /// m
    pub diameter: f64,
    /// Tangent to tangent, m.
    pub height: f64,
    /// Pressure lost from the top to the bottom, Pa.
    pub pressure_drop: f64,
    /// Shell and heads, kg.
    pub shell: f64,
}

/// Space between packed beds for a collector and a redistributor, m.
pub const BED_GAP: f64 = 0.6;

/// The trayed and the packed column side by side.
pub fn compare(col: &Column, d: &Summary) -> Result<(Fitting, Fitting)> {
    let rates = Rates::default();
    let allow = Allowances::default();
    let laid = trays::lay_out(col, d)?;
    let e = match col.trays.efficiency {
        Some(e) => e,
        None => efficiency::oconnell(col, d)?.overall,
    };
    let h = efficiency::height(
        d.shell_stages(),
        d.shell_feed_stage(),
        e,
        col.trays.spacing,
        allow,
    )?;
    let ts = &col.trays;
    let top = trays::hydraulics(&laid.layout, &laid.top, ts.turndown, ts.system_factor);
    let bottom = trays::hydraulics(&laid.layout, &laid.bottom, ts.turndown, ts.system_factor);
    let tray_drop = h.trays as f64 * 0.5 * (top.pressure_drop + bottom.pressure_drop);
    let trayed = Fitting {
        name: "sieve trays".to_string(),
        diameter: laid.layout.diameter,
        height: h.height,
        pressure_drop: tray_drop,
        shell: cost::vessel(laid.layout.diameter, h.height, col.p, &rates)?.mass,
    };
    let p = packing::find(&col.packing.name)?;
    let a = packing::size(&laid.top, &p, col.packing.flood)?;
    let b = packing::size(&laid.bottom, &p, col.packing.flood)?;
    let diameter = trays::standard_diameter(a.diameter.max(b.diameter));
    let beds = packing::beds(&p, d.shell_stages(), d.shell_feed_stage());
    let gaps = (beds.rectifying_beds + beds.stripping_beds).saturating_sub(1) as f64;
    let height = beds.total() + gaps * BED_GAP + allow.top + allow.bottom;
    let drop = packing::pressure_drop(&laid.top, &p, diameter) * beds.rectifying
        + packing::pressure_drop(&laid.bottom, &p, diameter) * beds.stripping;
    let packed = Fitting {
        name: p.name.to_string(),
        diameter,
        height,
        pressure_drop: drop,
        shell: cost::vessel(diameter, height, col.p, &rates)?.mass,
    };
    Ok((trayed, packed))
}
