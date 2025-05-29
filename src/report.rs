//! A design report in Markdown: the feed, the design, trays, a packed alternative, energy and
//! utilities, and the review, in that order, from one column description.

use crate::check::{self, Severity};
use crate::design;
use crate::efficiency::{self, Allowances};
use crate::error::Result;
use crate::packing;
use crate::spec::Column;
use crate::trays;
use crate::units::ZERO_CELSIUS;
use crate::utilities::{self, Prices};

fn num(v: f64, places: usize) -> String {
    format!("{v:.places$}")
}

fn c(t: f64) -> String {
    format!("{:.1} C", t - ZERO_CELSIUS)
}

/// The whole report.
pub fn markdown(col: &Column) -> Result<String> {
    let d = design::run(col)?;
    let z = col.z();
    let names: Vec<&str> = col.mix.components.iter().map(|c| c.name.as_str()).collect();
    let mut s = format!("# {}\n\n", col.name);
    s += &format!(
        "Top pressure {} kPa, {} liquid, designed by {}.\n\n",
        num(col.p, 1),
        col.mix.activity.name(),
        d.method.describe()
    );

    s += "## Feed and products\n\n";
    s += "| component | feed kmol/h | fraction | distillate kmol/h | bottoms kmol/h |\n";
    s += "|---|---:|---:|---:|---:|\n";
    for (i, n) in names.iter().enumerate() {
        s += &format!(
            "| {n} | {} | {} | {} | {} |\n",
            num(col.feed[i], 2),
            num(z[i], 4),
            num(d.d[i], 3),
            num(d.b[i], 3)
        );
    }
    s += &format!(
        "| total | {} | 1 | {} | {} |\n\n",
        num(col.total_feed(), 2),
        num(d.distillate(), 3),
        num(d.bottoms(), 3)
    );
    s += &format!("Feed q {} at the column pressure.\n\n", num(d.q, 3));

    s += "## Stages\n\n";
    s += &format!(
        "- minimum reflux {}, working reflux {} ({} times the minimum)\n",
        num(d.reflux_min, 3),
        num(d.reflux, 3),
        num(d.reflux / d.reflux_min, 2)
    );
    s += &format!(
        "- minimum stages {}, equilibrium stages {} with the reboiler, feed on stage {}\n",
        num(d.nmin, 2),
        num(d.stages, 2),
        d.feed_stage
    );
    s += &format!(
        "- above the feed L {} and V {} kmol/h, below L {} and V {} kmol/h\n\n",
        num(d.l, 1),
        num(d.v, 1),
        num(d.l_strip, 1),
        num(d.v_strip, 1)
    );

    let (top, bottom) = trays::loads(col, &d)?;
    let spacing = 0.6;
    let a = trays::size(&top, spacing, 0.8, 1.0)?;
    let b = trays::size(&bottom, spacing, 0.8, 1.0)?;
    let diameter = trays::standard_diameter(a.diameter.max(b.diameter));
    let mut layout = trays::Layout::standard(
        diameter,
        spacing,
        a.downcomer_fraction.max(b.downcomer_fraction),
    );
    if let Some(open) = trays::open_area_for(&layout, &[&top, &bottom], 0.7) {
        layout.hole_fraction = open;
    }
    let e = efficiency::oconnell(col, &d)?;
    let h = efficiency::height(
        d.stages,
        d.feed_stage,
        e.overall,
        spacing,
        Allowances::default(),
    )?;
    s += "## Sieve trays\n\n";
    s += &format!(
        "Diameter {} m at 600 mm spacing, sized to 80% of flood; weir {} m long, holes over {}% of the active area. \
         O'Connell efficiency {} gives {} real trays with the feed on tray {}, {} m tangent to tangent.\n\n",
        num(diameter, 2),
        num(layout.weir_length(), 3),
        num(layout.hole_fraction * 100.0, 1),
        num(e.overall, 2),
        h.trays,
        h.feed_tray,
        num(h.height, 1)
    );
    s += "| section | flood | pressure drop Pa | downcomer backup mm | residence s |\n";
    s += "|---|---:|---:|---:|---:|\n";
    for (name, load) in [("top", &top), ("bottom", &bottom)] {
        let hy = trays::hydraulics(&layout, load, 0.7, 1.0);
        s += &format!(
            "| {name} | {}% | {} | {} | {} |\n",
            num(hy.flood * 100.0, 0),
            num(hy.pressure_drop, 0),
            num(hy.backup * 1000.0, 0),
            num(hy.residence, 1)
        );
    }
    s += "\n";

    let p = packing::find("structured 250 45")?;
    let pa = packing::size(&top, &p, 0.7)?;
    let pb = packing::size(&bottom, &p, 0.7)?;
    let pd = trays::standard_diameter(pa.diameter.max(pb.diameter));
    let beds = packing::beds(&p, d.stages, d.feed_stage);
    let drop = packing::pressure_drop(&top, &p, pd) * beds.rectifying
        + packing::pressure_drop(&bottom, &p, pd) * beds.stripping;
    s += "## Packed alternative\n\n";
    s += &format!(
        "With {}: diameter {} m at 70% of flood, {} m of packing (HETP {} m), pressure drop {} kPa against {} kPa for the trays.\n\n",
        p.name,
        num(pd, 2),
        num(beds.total(), 1),
        num(packing::hetp(&p), 2),
        num(drop / 1000.0, 1),
        num(
            h.trays as f64 * trays::hydraulics(&layout, &bottom, 0.7, 1.0).pressure_drop / 1000.0,
            1
        )
    );

    let u = utilities::draw(&d.duties, Prices::default())?;
    s += "## Energy\n\n";
    s += &format!(
        "- condenser {} kW, condensing from {} to {}\n- reboiler {} kW at {}\n- cooling water {} m3/h\n",
        num(d.duties.condenser, 0),
        c(d.duties.t_condenser_in),
        c(d.duties.t_condenser_out),
        num(d.duties.reboiler, 0),
        c(d.duties.t_reboiler),
        num(u.water, 1)
    );
    match u.steam_level {
        Some(l) => {
            s += &format!("- {} {} kg/h\n", l.name, num(u.steam, 0));
        }
        None => s += "- no steam level is hot enough for the reboiler\n",
    }
    s += &format!("- running cost about {} a year\n\n", num(u.cost, 0));

    s += "## Review\n\n";
    let findings = check::check(col)?;
    if findings.is_empty() {
        s += "Nothing to look at.\n";
    }
    for f in findings {
        let tag = match f.severity {
            Severity::Warning => "**warning**",
            Severity::Note => "note",
        };
        s += &format!("- {tag}: {}\n", f.message);
    }
    Ok(s)
}
