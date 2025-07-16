//! A review of a column description: the things a second pair of eyes would ask about before
//! the design goes further. Warnings are worth stopping for; notes are worth knowing.

use crate::activity::Activity;
use crate::design::{self, Summary};
use crate::error::Result;
use crate::spec::{Column, Reflux};
use crate::trays;
use crate::units::ZERO_CELSIUS;

/// How much a finding matters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Severity {
    Note,
    Warning,
}

/// One thing to look at.
#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    pub severity: Severity,
    pub message: String,
}

fn warn(out: &mut Vec<Finding>, message: String) {
    out.push(Finding {
        severity: Severity::Warning,
        message,
    });
}

fn note(out: &mut Vec<Finding>, message: String) {
    out.push(Finding {
        severity: Severity::Note,
        message,
    });
}

/// Components that make a liquid far from ideal when mixed with hydrocarbons.
const POLAR: &[&str] = &[
    "water",
    "methanol",
    "ethanol",
    "1-propanol",
    "isopropanol",
    "1-butanol",
    "acetone",
    "acetic acid",
    "ethyl acetate",
];

/// Review a column: its description first, then its design.
pub fn check(col: &Column) -> Result<Vec<Finding>> {
    let mut out = Vec::new();
    let z = col.z();
    let names: Vec<&str> = col.mix.components.iter().map(|c| c.name.as_str()).collect();
    for (i, zi) in z.iter().enumerate() {
        if *zi < 1e-4 {
            note(
                &mut out,
                format!("{} is only a trace in the feed", names[i]),
            );
        }
    }
    let polar = names.iter().filter(|n| POLAR.contains(n)).count();
    if col.mix.activity == Activity::Ideal && polar > 0 && polar < names.len() {
        warn(
            &mut out,
            "the liquid is treated as ideal but mixes polar and non polar components: give a model"
                .to_string(),
        );
    }
    let (lk, hk) = (col.keys.light, col.keys.heavy);
    for (i, _) in names.iter().enumerate() {
        if i == lk || i == hk {
            continue;
        }
        let a = col
            .mix
            .alpha(i, hk, &z, col.mix.bubble_t(&z, col.p)?.t, col.p);
        let al = col
            .mix
            .alpha(lk, hk, &z, col.mix.bubble_t(&z, col.p)?.t, col.p);
        if a > 1.0 && a < al {
            note(
                &mut out,
                format!(
                    "{} boils between the keys and will split between the products",
                    names[i]
                ),
            );
        }
    }
    if let crate::thermo::FeedState::Q(q) | crate::thermo::FeedState::VapourFraction(q) =
        col.feed_state
    {
        if q < 0.0 {
            note(
                &mut out,
                "the feed is superheated; the stripping section runs short of vapour".into(),
            );
        }
    }
    let d = match design::run(col) {
        Ok(d) => d,
        Err(e) => {
            warn(
                &mut out,
                format!("the column cannot be designed as described: {e}"),
            );
            return Ok(out);
        }
    };
    review_design(col, &d, &mut out)?;
    out.sort_by(|a, b| b.severity.cmp(&a.severity));
    Ok(out)
}

fn review_design(col: &Column, d: &Summary, out: &mut Vec<Finding>) -> Result<()> {
    let ratio = d.reflux / d.reflux_min;
    if let Reflux::Ratio(_) = col.reflux {
        if ratio < 1.05 {
            warn(
                out,
                format!("the reflux is only {ratio:.2} times the minimum: stages run away"),
            );
        }
    }
    if ratio > 2.0 {
        note(
            out,
            format!("the reflux is {ratio:.2} times the minimum, more energy than usual"),
        );
    }
    let t = 0.5 * (d.duties.t_condenser_out + d.duties.t_reboiler);
    let alpha = col
        .mix
        .alpha(col.keys.light, col.keys.heavy, &col.z(), t, col.p);
    if alpha < 1.1 {
        warn(
            out,
            format!("the keys have a relative volatility of {alpha:.3}: a superfractionator"),
        );
    }
    if d.duties.t_condenser_out < ZERO_CELSIUS + 40.0 {
        warn(
            out,
            format!(
                "the overhead condenses at {:.1} C, too cold for cooling water: raise the pressure",
                d.duties.t_condenser_out - ZERO_CELSIUS
            ),
        );
    }
    if d.duties.t_reboiler > ZERO_CELSIUS + 240.0 {
        warn(
            out,
            format!(
                "the bottoms boil at {:.1} C, past high pressure steam: lower the pressure or fire a heater",
                d.duties.t_reboiler - ZERO_CELSIUS
            ),
        );
    }
    for (i, c) in col.mix.components.iter().enumerate() {
        let present = d.d[i] + d.b[i] > 1e-3 * col.total_feed();
        let covered = c.covers(d.duties.t_condenser_out) || c.covers(d.duties.t_reboiler);
        if present && !covered {
            note(
                out,
                format!(
                    "{} is outside its vapour pressure fit ({} to {} C) throughout the column",
                    c.name,
                    c.antoine.t_min,
                    c.fitted_to()
                ),
            );
        }
    }
    let (top, bottom) = trays::loads(col, d)?;
    let ts = &col.trays;
    let a = trays::size(&top, ts.spacing, ts.flood, ts.system_factor)?;
    let b = trays::size(&bottom, ts.spacing, ts.flood, ts.system_factor)?;
    let diameter = trays::standard_diameter(a.diameter.max(b.diameter));
    let mut layout = trays::Layout::standard(
        diameter,
        ts.spacing,
        a.downcomer_fraction.max(b.downcomer_fraction),
    );
    layout.weir_height = ts.weir;
    layout.hole_diameter = ts.hole;
    if let Some(open) = ts
        .open
        .or_else(|| trays::open_area_for(&layout, &[&top, &bottom], ts.turndown))
    {
        layout.hole_fraction = open;
    }
    for (name, load) in [("top", &top), ("bottom", &bottom)] {
        for p in trays::hydraulics(&layout, load, ts.turndown, ts.system_factor).problems() {
            note(
                out,
                format!("with the trays as laid out the {name} tray {p}"),
            );
        }
    }
    if diameter > 6.0 {
        warn(
            out,
            format!("a {diameter} m tower is very large: split the duty or raise the pressure"),
        );
    }
    Ok(())
}
