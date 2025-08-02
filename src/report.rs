//! A design report in Markdown: the feed, the design, trays, a packed alternative, energy and
//! utilities, and the review, in that order, from one column description.

use crate::check::{self, Severity};
use crate::control;
use crate::cost::{self, Rates};
use crate::design;
use crate::efficiency::{self, Allowances};
use crate::error::Result;
use crate::packing;
use crate::rigorous::{self, Setup};
use crate::spec::Column;
use crate::trays;
use crate::units::ZERO_CELSIUS;
use crate::utilities;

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

    let laid = trays::lay_out(col, &d)?;
    let (top, bottom, layout) = (laid.top, laid.bottom, laid.layout);
    let ts = &col.trays;
    let spacing = ts.spacing;
    let diameter = layout.diameter;
    let overall = match ts.efficiency {
        Some(e) => e,
        None => efficiency::oconnell(col, &d)?.overall,
    };
    let h = efficiency::height(
        d.shell_stages(),
        d.shell_feed_stage(),
        overall,
        spacing,
        Allowances::default(),
    )?;
    s += "## Sieve trays\n\n";
    s += &format!(
        "Diameter {} m at {} mm spacing, sized to {}% of flood; weir {} m long, holes over {}% of the active area. \
         An overall efficiency of {} gives {} real trays with the feed on tray {}, {} m tangent to tangent.\n\n",
        num(diameter, 2),
        num(spacing * 1000.0, 0),
        num(ts.flood * 100.0, 0),
        num(layout.weir_length(), 3),
        num(layout.hole_fraction * 100.0, 1),
        num(overall, 2),
        h.trays,
        h.feed_tray,
        num(h.height, 1)
    );
    s += "| section | flood | pressure drop Pa | downcomer backup mm | residence s |\n";
    s += "|---|---:|---:|---:|---:|\n";
    for (name, load) in [("top", &top), ("bottom", &bottom)] {
        let hy = trays::hydraulics(&layout, load, ts.turndown, ts.system_factor);
        s += &format!(
            "| {name} | {}% | {} | {} | {} |\n",
            num(hy.flood * 100.0, 0),
            num(hy.pressure_drop, 0),
            num(hy.backup * 1000.0, 0),
            num(hy.residence, 1)
        );
    }
    s += "\n";

    let p = packing::find(&col.packing.name)?;
    let pa = packing::size(&top, &p, col.packing.flood)?;
    let pb = packing::size(&bottom, &p, col.packing.flood)?;
    let pd = trays::standard_diameter(pa.diameter.max(pb.diameter));
    let beds = packing::beds(&p, d.shell_stages(), d.shell_feed_stage());
    let drop = packing::pressure_drop(&top, &p, pd) * beds.rectifying
        + packing::pressure_drop(&bottom, &p, pd) * beds.stripping;
    s += "## Packed alternative\n\n";
    s += &format!(
        "With {}: diameter {} m at {}% of flood, {} m of packing (HETP {} m), pressure drop {} kPa against {} kPa for the trays.\n\n",
        p.name,
        num(pd, 2),
        num(col.packing.flood * 100.0, 0),
        num(beds.total(), 1),
        num(packing::hetp(&p), 2),
        num(drop / 1000.0, 1),
        num(
            h.trays as f64 * trays::hydraulics(&layout, &bottom, ts.turndown, ts.system_factor).pressure_drop / 1000.0,
            1
        )
    );

    let u = utilities::draw(&d.duties, col.site.prices)?;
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

    s += &simulated(col, &d)?;
    s += &costed(col, &d)?;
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

/// The design simulated stage by stage, with the recoveries it reaches and the tray to
/// control on.
fn simulated(col: &Column, d: &design::Summary) -> Result<String> {
    let mut s = String::from("## Stage by stage check\n\n");
    let setup = Setup::from_design(col, d, 0.7);
    let p = match rigorous::simulate_energy(&col.mix, &setup) {
        Ok(p) => p,
        Err(e) => {
            s += &format!("The simulation did not settle: {e}.\n\n");
            return Ok(s);
        }
    };
    let (lk, hk) = (col.keys.light, col.keys.heavy);
    let names: Vec<&str> = col.mix.components.iter().map(|c| c.name.as_str()).collect();
    let got_l = p.d[lk] / col.feed[lk];
    let got_h = p.b[hk] / col.feed[hk];
    s += &format!(
        "Simulated with energy balances on {} stages and 0.7 kPa lost per stage: {} {}% to the distillate (asked {}%), {} {}% to the bottoms (asked {}%), in {} passes.\n\n",
        setup.stages,
        names[lk],
        num(got_l * 100.0, 2),
        num(col.keys.light_recovery * 100.0, 2),
        names[hk],
        num(got_h * 100.0, 2),
        num(col.keys.heavy_recovery * 100.0, 2),
        p.iterations
    );
    if let Ok(choice) = control::choose(&col.mix, &setup, 0.005) {
        s += &format!(
            "The temperature on stage {} answers the product split most strongly; the slope of the profile is steepest on stage {}.\n\n",
            choice.by_gain, choice.by_slope
        );
    }
    Ok(s)
}

/// What the trayed column costs at the default rates and the site's prices.
fn costed(col: &Column, d: &design::Summary) -> Result<String> {
    let rates = Rates {
        prices: col.site.prices,
        ..Rates::default()
    };
    let k = cost::cost(col, d, &rates)?;
    Ok(format!(
        "## Cost\n\n| item | installed |\n|---|---:|\n| shell, {} t | {} |\n| trays | {} |\n| exchangers, {} m2 | {} |\n| total | {} |\n\nEach year: {} of capital at a charge of {}%, {} of utilities.\n\n",
        num(k.vessel.mass / 1000.0, 1),
        num(k.shell_cost, 0),
        num(k.tray_cost, 0),
        num(k.condenser_area + k.reboiler_area, 0),
        num(k.exchanger_cost, 0),
        num(k.capital, 0),
        num(k.capital_per_year, 0),
        num(rates.capital_charge * 100.0, 0),
        num(k.energy_per_year, 0)
    ))
}
