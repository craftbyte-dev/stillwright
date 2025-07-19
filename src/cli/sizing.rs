//! Commands that size, price and tune a designed column.

use super::*;

pub(super) fn trays_command(
    args: &TraysArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let TraysArgs {
        file,
        spacing,
        flood,
        system_factor,
        turndown,
        weir,
        hole,
        open,
        efficiency,
        svg: drawing,
    } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let t = &col.trays;
    let length = |v: &Option<String>, fallback: f64| -> Result<f64> {
        v.as_deref()
            .map(units::length)
            .transpose()
            .map(|v| v.unwrap_or(fallback))
    };
    let ts = length(&spacing, t.spacing)?;
    let flood = flood.unwrap_or(t.flood);
    let system_factor = system_factor.unwrap_or(t.system_factor);
    let turndown = turndown.unwrap_or(t.turndown);
    let (weir, hole) = (length(&weir, t.weir)?, length(&hole, t.hole)?);
    let open = open.or(t.open);
    let efficiency = efficiency.or(t.efficiency);
    let (top, bottom) = trays::loads(&col, &d)?;
    let a = trays::size(&top, ts, flood, system_factor)?;
    let b = trays::size(&bottom, ts, flood, system_factor)?;
    let chosen = trays::standard_diameter(a.diameter.max(b.diameter));
    let mut s = format!(
        "{}: sieve trays at {} mm spacing, sized to {}% of flood\n",
        col.name,
        tidy(ts * 1000.0),
        tidy(flood * 100.0)
    );
    s += &format!(
        "{:<8} {:>8} {:>8} {:>9} {:>11} {:>10} {:>9}\n",
        "section", "F_LV", "C_sb m/s", "flood m/s", "downcomer %", "diameter m", "at chosen"
    );
    for (name, load, sz) in [("top", &top, &a), ("bottom", &bottom, &b)] {
        s += &format!(
            "{:<8} {:>8.4} {:>8.4} {:>9.3} {:>11.1} {:>10.3} {:>8.0}%\n",
            name,
            sz.flow_parameter,
            sz.csb,
            sz.u_flood,
            sz.downcomer_fraction * 100.0,
            sz.diameter,
            100.0 * trays::percent_flood(load, ts, chosen, system_factor)
        );
    }
    let mut layout =
        trays::Layout::standard(chosen, ts, a.downcomer_fraction.max(b.downcomer_fraction));
    layout.weir_height = weir;
    layout.hole_diameter = hole;
    let open = match open {
        Some(f) => f,
        None => trays::open_area_for(&layout, &[&top, &bottom], turndown).unwrap_or(0.04),
    };
    layout.hole_fraction = open;
    layout.validate()?;
    s += &format!(
        "diameter {} m, weir {:.3} m long and {} mm high, {} mm holes over {}% of the active area\n",
        tidy(chosen),
        layout.weir_length(),
        tidy(layout.weir_height * 1000.0),
        tidy(layout.hole_diameter * 1000.0),
        tidy(open * 100.0)
    );
    s += &format!(
        "{:<8} {:>9} {:>9} {:>10} {:>11} {:>8}\n",
        "section", "dP Pa", "head mm", "backup mm", "residence s", "weep at"
    );
    let mut problems = Vec::new();
    for (name, load) in [("top", &top), ("bottom", &bottom)] {
        let h = trays::hydraulics(&layout, load, turndown, system_factor);
        s += &format!(
            "{:<8} {:>9.0} {:>9.1} {:>10.0} {:>11.1} {:>6.1} m/s\n",
            name,
            h.pressure_drop,
            h.head * 1000.0,
            h.backup * 1000.0,
            h.residence,
            h.weeping.weep_velocity
        );
        problems.extend(h.problems().into_iter().map(|p| format!("{name} tray {p}")));
    }
    let oc = efficiency::oconnell(&col, &d)?;
    let e = efficiency.unwrap_or(oc.overall);
    let h = efficiency::height(
        d.shell_stages(),
        d.shell_feed_stage(),
        e,
        ts,
        efficiency::Allowances::default(),
    )?;
    s += &match efficiency {
        Some(_) => format!("overall efficiency {} as given", tidy(e)),
        None => format!(
            "O'Connell efficiency {:.2} (alpha {:.2}, viscosity {:.3} mPa s at {})",
            e,
            oc.alpha,
            oc.viscosity,
            sys.temperature(oc.t_mean, 1)
        ),
    };
    s += &format!(
        ": {} real trays, feed on tray {}, {} tangent to tangent\n",
        h.trays,
        h.feed_tray,
        sys.length(h.height)
    );
    if let Some(path) = &drawing {
        let e = trays::envelope(&layout, &bottom, system_factor);
        let title = format!("{}: bottom tray", col.name);
        save(path, &svg::envelope(&e, &title))?;
        s += &format!("envelope written to {}\n", path.display());
    }
    for p in &problems {
        s += &format!("check: {p}\n");
    }
    write_out(out, &s)?;
    Ok(if problems.is_empty() { 0 } else { 3 })
}

pub(super) fn pressure_command(
    args: &PressureArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let PressureArgs {
        file,
        coolant,
        approach,
        tray_drop,
        trays,
        max_bottom,
    } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let n = trays.unwrap_or(((d.stages - 1.0) / 0.6).ceil() as usize);
    let basis = pressure::Basis {
        coolant: units::temperature(&coolant)?,
        approach,
        tray_drop: units::pressure_difference(&tray_drop)?,
        max_bottom: max_bottom.as_deref().map(units::temperature).transpose()?,
        ..pressure::Basis::default()
    };
    let xd = crate::numeric::normalise(&d.d)?;
    let xb = crate::numeric::normalise(&d.b)?;
    let ch = pressure::choose(&col.mix, &xd, &xb, n, basis)?;
    let mut s = format!(
        "{}: distillate condenses at {} under {}\n",
        col.name,
        sys.temperature(basis.coolant + basis.approach, 1),
        sys.pressure(ch.condensing)
    );
    s += &format!(
        "{}, reflux drum {}, top {}, reboiler {} over {} trays\n",
        ch.condenser.describe(),
        sys.pressure(ch.reflux_drum),
        sys.pressure(ch.top),
        sys.pressure(ch.bottom),
        n
    );
    s += &format!("bottoms boil at {}", sys.temperature(ch.t_bottom, 1));
    s += if ch.held_down {
        ", held down to the bottoms limit\n"
    } else {
        "\n"
    };
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn utilities_command(
    args: &UtilitiesArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let UtilitiesArgs {
        file,
        steam_price,
        water_price,
        hours,
        water_in,
    } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let site = col.site.prices;
    let hours = hours.unwrap_or(site.hours);
    let prices = utilities::Prices {
        steam: steam_price.unwrap_or(site.steam),
        water: water_price.unwrap_or(site.water),
        hours,
        water_in: match water_in {
            Some(t) => units::temperature(&t)?,
            None => site.water_in,
        },
        ..site
    };
    let u = utilities::draw(&d.duties, prices)?;
    let mut s = format!("{}\n", col.name);
    s += &duty_lines(&d.duties, sys);
    s += &format!("cooling water {}\n", sys.water(u.water));
    if let Some(l) = u.steam_level {
        s += &format!(
            "{} at {} kPa gauge ({}): {}\n",
            l.name,
            tidy(l.gauge),
            sys.temperature(l.temperature(), 1),
            sys.mass_flow(u.steam)
        );
    }
    s += &format!(
        "running cost {} a year over {} hours\n",
        tidy(u.cost.round()),
        tidy(hours)
    );
    for n in &u.notes {
        s += &format!("check: {n}\n");
    }
    write_out(out, &s)?;
    Ok(if u.notes.is_empty() { 0 } else { 3 })
}

pub(super) fn cost_command(
    args: &CostArgs,
    _sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let CostArgs {
        file,
        vessel_price,
        capital_charge,
        steam_price,
    } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let mut rates = cost::Rates {
        vessel: vessel_price,
        capital_charge,
        prices: col.site.prices,
        ..cost::Rates::default()
    };
    if let Some(price) = steam_price {
        rates.prices.steam = price;
    }
    let k = cost::cost(&col, &d, &rates)?;
    let mut s = format!(
        "{}: {} m across, {:.1} m tall, {} trays\n",
        col.name,
        tidy(k.diameter),
        k.height,
        k.trays
    );
    s += &format!(
        "shell {:.0} mm thick at a design pressure of {:.0} kPa gauge, {:.1} t\n",
        k.vessel.thickness * 1000.0,
        k.vessel.design_pressure,
        k.vessel.mass / 1000.0
    );
    s += &format!(
        "condenser {:.0} m2, reboiler {:.0} m2\n",
        k.condenser_area, k.reboiler_area
    );
    s += &format!(
        "capital {:.0}: shell {:.0}, trays {:.0}, exchangers {:.0}\n",
        k.capital, k.shell_cost, k.tray_cost, k.exchanger_cost
    );
    s += &format!(
        "each year: capital {:.0}, utilities {:.0}, together {:.0}\n",
        k.capital_per_year, k.energy_per_year, k.total_per_year
    );
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn optimise_command(
    args: &OptimiseArgs,
    _sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let OptimiseArgs {
        file,
        from,
        to,
        steps,
        capital_charge,
        steam_price,
    } = args.clone();
    let col = spec::load(&file)?;
    let mut rates = cost::Rates {
        capital_charge,
        ..cost::Rates::default()
    };
    rates.prices.steam = steam_price;
    let o = cost::optimise(&col, &rates, from, to, steps)?;
    let mut s = format!(
        "{}: yearly cost against reflux\n{:>7} {:>7} {:>6} {:>9} {:>10} {:>11} {:>11}\n",
        col.name, "R/Rmin", "R", "trays", "height m", "capital", "utilities", "per year"
    );
    for (i, t) in o.trials.iter().enumerate() {
        s += &format!(
            "{:>7.3} {:>7.3} {:>6} {:>9.1} {:>10.0} {:>11.0} {:>11.0}{}\n",
            t.times_minimum,
            t.reflux,
            t.costing.trays,
            t.costing.height,
            t.costing.capital,
            t.costing.energy_per_year,
            t.costing.total_per_year,
            if i == o.best { "  least" } else { "" }
        );
    }
    s += &format!(
        "the cheapest reflux is about {:.2} times the minimum\n",
        o.refined
    );
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn heatpump_command(
    args: &HeatpumpArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let HeatpumpArgs {
        file,
        approach,
        efficiency,
        power_price,
        steam_price,
    } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let prices = utilities::Prices {
        steam: steam_price,
        ..utilities::Prices::default()
    };
    let h = heatpump::evaluate(&col, &d, approach, efficiency, power_price, prices)?;
    let mut s = format!(
        "{}: compress the overhead from {} to {} kPa, a ratio of {:.2}\n",
        col.name,
        tidy(h.suction),
        tidy((h.discharge * 10.0).round() / 10.0),
        h.pressure_ratio()
    );
    s += &format!(
        "it then condenses at {} against bottoms at {}, leaving the compressor at {}\n",
        sys.temperature(h.condense_at, 1),
        sys.temperature(d.duties.t_reboiler, 1),
        sys.temperature(h.t_discharge, 1)
    );
    s += &format!(
        "compressor {} kW for a {} condenser: a coefficient of performance of {:.1}\n",
        tidy(h.power.round()),
        sys.duty(d.duties.condenser),
        h.cop
    );
    s += &format!(
        "each year: power {:.0} against steam {:.0}, {} {:.0}\n",
        h.power_cost,
        h.steam_cost,
        if h.saving() >= 0.0 {
            "saving"
        } else {
            "losing"
        },
        h.saving().abs()
    );
    let mut code = 0;
    if h.pressure_ratio() > 3.0 {
        s += "check: a ratio above 3 needs more than one stage of compression\n";
        code = 3;
    }
    if h.saving() < 0.0 {
        s += "check: the lift is too great for recompression to pay here\n";
        code = 3;
    }
    write_out(out, &s)?;
    Ok(code)
}

pub(super) fn preheat_command(
    args: &PreheatArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let PreheatArgs { file, approach, u } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let h = preheat::evaluate(&col, &d, approach, u)?;
    let mut s = format!(
        "{}: {} passes from the bottoms to the feed\n",
        col.name,
        sys.duty(h.duty)
    );
    s += &format!(
        "feed {} to {}, bottoms {} to {}, {:.0} m2 of exchanger\n",
        sys.temperature(h.feed_in, 1),
        sys.temperature(h.feed_out, 1),
        sys.temperature(h.bottoms_in, 1),
        sys.temperature(h.bottoms_out, 1),
        h.area
    );
    s += &format!(
        "feed q {:.3} to {:.3}; reboiler {} to {}, saving {}\n",
        h.q_before,
        h.q_after,
        sys.duty(d.duties.reboiler),
        sys.duty(h.after.duties.reboiler),
        sys.duty(h.saved)
    );
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn control_command(
    args: &ControlArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let ControlArgs { file, nudge } = args.clone();
    let col = spec::load(&file)?;
    let d = design::run(&col)?;
    let setup = rigorous::Setup::from_design(&col, &d, 0.7);
    let c = control::choose(&col.mix, &setup, nudge)?;
    let mut s = format!(
        "{}: stage temperatures and their answer to {}% of the feed moved overhead\n{:>5} {:>10} {:>9} {:>11}\n",
        col.name,
        tidy(nudge * 100.0),
        "stage",
        "T",
        "slope K",
        "gain K/%"
    );
    for st in &c.stages {
        let mark = match (st.stage == c.by_slope, st.stage == c.by_gain) {
            (true, true) => "  steepest and most sensitive",
            (true, false) => "  steepest",
            (false, true) => "  most sensitive",
            _ => "",
        };
        s += &format!(
            "{:>5} {:>10} {:>9.2} {:>11.2}{mark}\n",
            st.stage,
            sys.temperature(st.t, 2),
            st.slope,
            st.gain
        );
    }
    s += &format!(
        "control on stage {}{}\n",
        c.by_gain,
        if c.by_gain == c.by_slope {
            ", which both tests agree on".to_string()
        } else {
            format!("; the slope alone would say {}", c.by_slope)
        }
    );
    write_out(out, &s)?;
    Ok(0)
}

/// The elevation sketch of a column as the design, the trays and the packing settings size it.
pub(super) fn sketch(col: &spec::Column, packed: bool) -> Result<svg::Sketch> {
    let d = design::run(col)?;
    let ts = &col.trays;
    let (top, bottom) = trays::loads(col, &d)?;
    let allow = efficiency::Allowances::default();
    if packed {
        let p = packing::find(&col.packing.name)?;
        let a = packing::size(&top, &p, col.packing.flood)?;
        let b = packing::size(&bottom, &p, col.packing.flood)?;
        let beds = packing::beds(&p, d.shell_stages(), d.shell_feed_stage());
        let mut list = Vec::new();
        let mut at = allow.top;
        let gap = 0.6;
        for (height, count) in [
            (beds.rectifying, beds.rectifying_beds),
            (beds.stripping, beds.stripping_beds),
        ] {
            let each = height / count.max(1) as f64;
            for _ in 0..count {
                if each > 0.0 {
                    list.push((at, at + each));
                }
                at += each + gap;
            }
        }
        let feed_depth =
            allow.top + beds.rectifying + gap * beds.rectifying_beds as f64 - gap / 2.0;
        return Ok(svg::Sketch {
            title: format!("{}: {}", col.name, p.name),
            diameter: trays::standard_diameter(a.diameter.max(b.diameter)),
            height: at - gap + allow.bottom,
            top_space: allow.top,
            bottom_space: allow.bottom,
            trays: 0,
            feed_tray: 0,
            beds: list,
            feed_depth,
        });
    }
    let a = trays::size(&top, ts.spacing, ts.flood, ts.system_factor)?;
    let b = trays::size(&bottom, ts.spacing, ts.flood, ts.system_factor)?;
    let e = match ts.efficiency {
        Some(e) => e,
        None => efficiency::oconnell(col, &d)?.overall,
    };
    let h = efficiency::height(d.shell_stages(), d.shell_feed_stage(), e, ts.spacing, allow)?;
    Ok(svg::Sketch {
        title: format!("{}: sieve trays", col.name),
        diameter: trays::standard_diameter(a.diameter.max(b.diameter)),
        height: h.height,
        top_space: allow.top,
        bottom_space: allow.bottom,
        trays: h.trays,
        feed_tray: h.feed_tray,
        beds: Vec::new(),
        feed_depth: 0.0,
    })
}
