//! Commands that design, size and simulate a column.

use super::*;

pub(super) fn mccabe_command(
    args: &McCabeArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let mix = mixture(
        component::find_all(&[&args.light, &args.heavy])?,
        args.ideal,
    );
    let p = units::pressure(&args.pressure)?;
    let curve = mccabe::Curve { mix: &mix, p };
    let z = [args.zf, 1.0 - args.zf];
    let q = match (&args.q, &args.feed_temperature) {
        (Some(q), _) => *q,
        (None, Some(t)) => thermo::q_value(
            &mix,
            &z,
            p,
            thermo::FeedState::Temperature(units::temperature(t)?),
        )?,
        (None, None) => 1.0,
    };
    let min = mccabe::minimum_reflux(&curve, args.zf, q, args.xd, args.xb)?;
    let reflux = parse_reflux(&args.reflux)?.resolve(min.reflux);
    let spec = mccabe::Spec {
        feed: units::molar_flow(&args.feed)?,
        zf: args.zf,
        q,
        xd: args.xd,
        xb: args.xb,
        reflux,
        murphree: args.murphree,
    };
    let (nmin, _) = mccabe::minimum_stages(&curve, args.xd, args.xb)?;
    let mut side_line = None;
    let d = if args.open_steam {
        mccabe::open_steam(&curve, &spec)?
    } else if let (Some(flow), Some(xs)) = (&args.side_draw, args.side_x) {
        let sd = mccabe::side_draw(&curve, &spec, units::molar_flow(flow)?, xs)?;
        side_line = Some(format!(
            "side stream {} kmol/h at {} from stage {}, {} kmol/h of liquid below it\n",
            tidy(sd.side),
            tidy(sd.xs),
            sd.side_stage,
            tidy(sd.l_middle)
        ));
        sd.design
    } else {
        mccabe::design(&curve, &spec)?
    };
    let (a, b) = (&mix.components[0].name, &mix.components[1].name);
    let mut s = format!(
        "{a} from {b} at {}, {} liquid\n",
        sys.pressure(p),
        mix.activity.name()
    );
    s += &format!("feed q {:.3} ({})\n", q, describe_q(q));
    s += &format!(
        "minimum reflux {:.3}{}, minimum stages {:.2}\n",
        min.reflux,
        if min.tangent {
            " (a tangent pinch)"
        } else {
            ""
        },
        nmin
    );
    s += &format!(
        "reflux {:.3} ({:.2} times the minimum), boilup {:.3}\n",
        d.reflux,
        d.reflux / min.reflux,
        d.boilup
    );
    if let Some(line) = &side_line {
        s += line;
    }
    s += &if args.open_steam {
        format!(
            "stages {:.2} stripped by {} kmol/h of live {b}, feed on stage {} from the top\n",
            d.stages,
            tidy(d.v_strip),
            d.feed_stage
        )
    } else {
        format!(
            "stages {:.2} with the reboiler{}, feed on stage {} from the top\n",
            d.stages,
            if args.partial {
                " and the partial condenser"
            } else {
                ""
            },
            d.feed_stage
        )
    };
    s += &format!(
        "distillate {} and bottoms {} kmol/h; above the feed L {} V {}, below L {} V {}\n",
        tidy(d.d),
        tidy(d.b),
        tidy(d.l),
        tidy(d.v),
        tidy(d.l_strip),
        tidy(d.v_strip)
    );
    let balance = if args.partial {
        energy::duties_partial
    } else {
        energy::duties
    };
    let duty = balance(
        &mix,
        &energy::Stream {
            flow: spec.feed,
            z: z.to_vec(),
        },
        q,
        &energy::Stream {
            flow: d.d,
            z: vec![args.xd, 1.0 - args.xd],
        },
        &energy::Stream {
            flow: d.b,
            z: vec![args.xb, 1.0 - args.xb],
        },
        d.reflux,
        p,
    )?;
    s += &duty_lines(&duty, sys);
    if let Some(path) = &args.svg {
        let points: Vec<(f64, f64)> = (0..=100)
            .map(|i| {
                let x = i as f64 / 100.0;
                curve.y(x).map(|y| (x, y))
            })
            .collect::<Result<_>>()?;
        let title = format!("{a} and {b} at {} kPa, R {:.2}", tidy(p), d.reflux);
        save(path, &svg::mccabe(&points, &d, &spec, &title))?;
        s += &format!("diagram written to {}\n", path.display());
    }
    if let Some(path) = &args.csv {
        let header: Vec<String> = ["stage", "x", "y"].iter().map(|h| h.to_string()).collect();
        let mut t = crate::table::Csv::new(&header);
        for (i, (x, y)) in d.steps.iter().enumerate() {
            t.numbers(&[(i + 1) as f64, *x, *y]);
        }
        save(path, &t.text())?;
        s += &format!("stages written to {}\n", path.display());
    }
    if args.steps {
        s += &format!("{:>6} {:>8} {:>8}\n", "stage", "x", "y");
        for (i, (x, y)) in d.steps.iter().enumerate() {
            s += &format!("{:>6} {:>8.4} {:>8.4}\n", i + 1, x, y);
        }
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn shortcut_command(
    args: &ShortcutArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let (comps, feed) = parse_amounts(&args.feed)?;
    let mix = mixture(comps, args.ideal);
    let find = |name: &str| -> Result<usize> {
        let c = component::find(name)?;
        mix.index(&c.name)
            .ok_or_else(|| Error::spec(format!("{} is not in the feed", c.name)))
    };
    let keys = shortcut::Keys {
        light: find(&args.light)?,
        heavy: find(&args.heavy)?,
        light_recovery: args.recovery,
        heavy_recovery: args.heavy_recovery.unwrap_or(args.recovery),
    };
    let p = units::pressure(&args.pressure)?;
    let z = crate::numeric::normalise(&feed)?;
    let q = feed_q(&mix, &z, p, args.q, args.feed_temperature.as_deref())?;
    let choice = parse_reflux(&args.reflux)?;
    let r = shortcut::design(&mix, &feed, p, q, keys, |rmin| choice.resolve(rmin))?;
    let c = |t: f64| t - units::ZERO_CELSIUS;
    let mut s = format!(
        "shortcut design, {} to {} at {}, feed q {:.3}\n",
        mix.components[keys.light].name,
        mix.components[keys.heavy].name,
        sys.pressure(p),
        q
    );
    s += &format!(
        "{:<15} {:>10} {:>11} {:>10} {:>7}\n",
        "component", "feed", "distillate", "bottoms", "alpha"
    );
    for (i, comp) in mix.components.iter().enumerate() {
        s += &format!(
            "{:<15} {:>10.3} {:>11.3} {:>10.3} {:>7.3}\n",
            comp.name, feed[i], r.split.d[i], r.split.b[i], r.split.alpha[i]
        );
    }
    s += &format!(
        "top {:.2} C, bottom {:.2} C\n",
        c(r.split.t_top),
        c(r.split.t_bottom)
    );
    s += &format!(
        "minimum stages {:.2}, minimum reflux {:.3}\n",
        r.split.nmin, r.underwood.reflux_min
    );
    s += &format!(
        "reflux {:.3} ({:.2} times the minimum): {:.2} stages with the reboiler, feed on stage {}\n",
        r.reflux,
        r.reflux / r.underwood.reflux_min,
        r.stages,
        r.feed_stage()
    );
    let duty = energy::duties(
        &mix,
        &energy::Stream {
            flow: feed.iter().sum(),
            z: z.clone(),
        },
        q,
        &energy::Stream::from_flows(&r.split.d),
        &energy::Stream::from_flows(&r.split.b),
        r.reflux,
        p,
    )?;
    s += &duty_lines(&duty, sys);
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn info(col: &spec::Column, sys: units::System) -> Result<String> {
    let z = col.z();
    let bubble = col.mix.bubble_t(&z, col.p)?;
    let dew = col.mix.dew_t(&z, col.p)?;
    let q = col.q()?;
    let mut s = format!(
        "{}\npressure {}, {} liquid\n",
        col.name,
        sys.pressure(col.p),
        col.mix.activity.name()
    );
    s += &format!(
        "feed {}, q {:.3} ({}), bubble point {}, dew point {}\n",
        sys.flow(col.total_feed()),
        q,
        describe_q(q),
        sys.temperature(bubble.t, 2),
        sys.temperature(dew.t, 2)
    );
    s += &format!(
        "{:<15} {:>9} {:>10} {:>12}\n",
        "component",
        "fraction",
        sys.flow_unit(),
        "boils at"
    );
    for (i, comp) in col.mix.components.iter().enumerate() {
        s += &format!(
            "{:<15} {:>9.4} {:>10.3} {:>12}\n",
            comp.name,
            z[i],
            sys.flow_value(col.feed[i]),
            sys.temperature(comp.normal_boiling_point(), 1)
        );
    }
    let k = &col.keys;
    s += &format!(
        "keys {} (light, {}% to the distillate) and {} (heavy, {}% to the bottoms)\n",
        col.mix.components[k.light].name,
        tidy(k.light_recovery * 100.0),
        col.mix.components[k.heavy].name,
        tidy(k.heavy_recovery * 100.0)
    );
    s += &match col.reflux {
        Reflux::Ratio(r) => format!("reflux ratio {}\n", tidy(r)),
        Reflux::TimesMinimum(m) => format!("reflux {} times the minimum\n", tidy(m)),
    };
    if col.murphree < 1.0 {
        s += &format!("Murphree efficiency {}\n", tidy(col.murphree));
    }
    Ok(s)
}

pub(super) fn design_text(
    col: &spec::Column,
    d: &design::Summary,
    steps: bool,
    sys: units::System,
) -> String {
    let mut s = format!("{}: {}\n", col.name, d.method.describe());
    if d.partial_condenser {
        s += "partial condenser: the distillate leaves as vapour and the condenser is the first stage\n";
    }
    if d.steam > 0.0 {
        s += &format!(
            "stripped by {} of live {} under the bottom tray, which condenses into the bottoms\n",
            sys.flow(d.steam),
            col.mix.components[col.keys.heavy].name
        );
    }
    s += &format!(
        "minimum reflux {:.3}, minimum stages {:.2}\n",
        d.reflux_min, d.nmin
    );
    s += &format!(
        "reflux {:.3} ({:.2} times the minimum), {:.2} equilibrium stages {}, feed on stage {}\n",
        d.reflux,
        d.reflux / d.reflux_min,
        d.stages,
        if d.steam > 0.0 {
            "all of them trays"
        } else {
            "with the reboiler"
        },
        d.feed_stage
    );
    s += &format!(
        "{:<15} {:>11} {:>10}\n",
        "component", "distillate", "bottoms"
    );
    let f = |v: f64| sys.flow_value(v);
    for (i, c) in col.mix.components.iter().enumerate() {
        s += &format!("{:<15} {:>11.3} {:>10.3}\n", c.name, f(d.d[i]), f(d.b[i]));
    }
    s += &format!(
        "{:<15} {:>11.3} {:>10.3}\n",
        format!("total {}", sys.flow_unit()),
        f(d.distillate()),
        f(d.bottoms())
    );
    s += &format!(
        "above the feed L {} V {}, below L {} V {} {}\n",
        tidy(f(d.l)),
        tidy(f(d.v)),
        tidy(f(d.l_strip)),
        tidy(f(d.v_strip)),
        sys.flow_unit()
    );
    s += &duty_lines(&d.duties, sys);
    if steps && !d.steps.is_empty() {
        s += &format!("{:>6} {:>8} {:>8}\n", "stage", "x", "y");
        for (i, (x, y)) in d.steps.iter().enumerate() {
            s += &format!("{:>6} {:>8.4} {:>8.4}\n", i + 1, x, y);
        }
    }
    s
}

pub(super) fn packing_command(
    file: &std::path::Path,
    name: Option<&str>,
    flood: Option<f64>,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    if name == Some("list") {
        let mut s = format!(
            "{:<36} {:>8} {:>9} {:>7}\n",
            "packing", "Fp 1/m", "a m2/m3", "HETP m"
        );
        for p in packing::CATALOGUE {
            s += &format!(
                "{:<36} {:>8.0} {:>9.0} {:>7.2}\n",
                p.name,
                p.fp,
                p.area,
                packing::hetp(p)
            );
        }
        write_out(out, &s)?;
        return Ok(0);
    }
    let col = spec::load(file)?;
    let p = packing::find(name.unwrap_or(&col.packing.name))?;
    let flood = flood.unwrap_or(col.packing.flood);
    let d = design::run(&col)?;
    let (top, bottom) = trays::loads(&col, &d)?;
    let a = packing::size(&top, &p, flood)?;
    let b = packing::size(&bottom, &p, flood)?;
    let chosen = trays::standard_diameter(a.diameter.max(b.diameter));
    let beds = packing::beds(&p, d.shell_stages(), d.shell_feed_stage());
    let mut s = format!(
        "{}: {}, sized to {}% of flood\n",
        col.name,
        p.name,
        tidy(flood * 100.0)
    );
    s += &format!(
        "{:<8} {:>8} {:>10} {:>10} {:>9} {:>9}\n",
        "section", "F_LV", "flood m/s", "diameter m", "at chosen", "dP Pa/m"
    );
    let mut problems = Vec::new();
    let mut drop = 0.0;
    for (sec, load, sz, height) in [
        ("top", &top, &a, beds.rectifying),
        ("bottom", &bottom, &b, beds.stripping),
    ] {
        let dp = packing::pressure_drop(load, &p, chosen);
        drop += dp * height;
        s += &format!(
            "{:<8} {:>8.4} {:>10.3} {:>10.3} {:>8.0}% {:>9.0}\n",
            sec,
            sz.flow_parameter,
            sz.u_flood,
            sz.diameter,
            100.0 * packing::percent_flood(load, &p, chosen),
            dp
        );
        let wetting =
            load.liquid_volume() * 3600.0 / (std::f64::consts::PI * chosen * chosen / 4.0);
        if wetting < packing::min_wetting(&p) {
            problems.push(format!(
                "{sec} liquid rate of {wetting:.2} m3/m2h is below the {} this packing needs to wet",
                packing::min_wetting(&p)
            ));
        }
    }
    s += &format!(
        "diameter {}, HETP {}: {} above the feed in {}, {} below in {}\n",
        sys.length(chosen),
        sys.length(packing::hetp(&p)),
        sys.length(beds.rectifying),
        plural(beds.rectifying_beds, "bed"),
        sys.length(beds.stripping),
        plural(beds.stripping_beds, "bed")
    );
    s += &format!(
        "packed height {}, pressure drop {}; {:.0} Pa/m at flood\n",
        sys.length(beds.total()),
        sys.pressure_drop(drop),
        packing::flood_pressure_drop(&p)
    );
    for p in &problems {
        s += &format!("check: {p}\n");
    }
    write_out(out, &s)?;
    Ok(if problems.is_empty() { 0 } else { 3 })
}

pub(super) fn rigorous_command(args: &RigorousArgs, out: &mut dyn Write) -> Result<u8> {
    let col = spec::load(&args.file)?;
    let d = design::run(&col)?;
    let distillate = match &args.distillate {
        Some(text) => units::molar_flow(text)?,
        None => d.distillate(),
    };
    let base =
        rigorous::Setup::from_design(&col, &d, units::pressure_difference(&args.stage_drop)?);
    let setup = rigorous::Setup {
        stages: args.stages.unwrap_or(base.stages),
        feed_stage: args.feed_stage.unwrap_or(base.feed_stage),
        distillate,
        reflux: args.reflux.unwrap_or(base.reflux),
        murphree: args.murphree,
        side: match (args.side_stage, &args.side_flow) {
            (Some(stage), Some(flow)) => Some(rigorous::SideDraw {
                stage,
                flow: units::molar_flow(flow)?,
            }),
            _ => None,
        },
        ..base
    };
    let targets = rigorous::Targets {
        light: col.keys.light,
        heavy: col.keys.heavy,
        light_recovery: col.keys.light_recovery,
        heavy_recovery: col.keys.heavy_recovery,
    };
    let (setup, p) = if args.meet {
        rigorous::meet(&col.mix, &setup, &targets)?
    } else if args.constant_overflow {
        let p = rigorous::simulate(&col.mix, &setup)?;
        (setup, p)
    } else {
        let p = rigorous::simulate_energy(&col.mix, &setup)?;
        (setup, p)
    };
    if args.json {
        let text = to_json(&Labelled {
            name: &col.name,
            components: col.mix.components.iter().map(|c| c.name.as_str()).collect(),
            result: &p,
        })?;
        write_out(out, &text)?;
        return Ok(0);
    }
    let (lk, hk) = (col.keys.light, col.keys.heavy);
    let names: Vec<String> = col.mix.components.iter().map(|c| c.name.clone()).collect();
    let mut s = format!(
        "{}: {} stages, feed on {}, distillate {} kmol/h, reflux {:.3}, {} in {} passes\n",
        col.name,
        setup.stages,
        setup.feed_stage,
        tidy(setup.distillate),
        setup.reflux,
        if args.constant_overflow {
            "constant molal overflow"
        } else {
            "energy balanced"
        },
        p.iterations
    );
    s += &format!(
        "{:>5} {:>8} {:>8} {:>9} {:>9} {:>9} {:>9}\n",
        "stage",
        "T C",
        "P kPa",
        "L kmol/h",
        "V kmol/h",
        short(&names[lk]),
        short(&names[hk])
    );
    for j in 0..setup.stages {
        s += &format!(
            "{:>5} {:>8.2} {:>8.2} {:>9.2} {:>9.2} {:>9.4} {:>9.4}\n",
            j + 1,
            p.t[j] - units::ZERO_CELSIUS,
            p.p[j],
            p.l[j],
            p.v[j],
            p.x[j][lk],
            p.x[j][hk]
        );
    }
    let rec_l = p.d[lk] / col.feed[lk];
    let rec_h = p.b[hk] / col.feed[hk];
    s += &format!(
        "{} to the distillate {:.2}% (asked {}%), {} to the bottoms {:.2}% (asked {}%)\n",
        names[lk],
        rec_l * 100.0,
        tidy(col.keys.light_recovery * 100.0),
        names[hk],
        rec_h * 100.0,
        tidy(col.keys.heavy_recovery * 100.0)
    );
    if let Some(d) = setup.side {
        let total: f64 = p.side.iter().sum();
        let parts: Vec<String> = names
            .iter()
            .zip(&p.side)
            .map(|(n, f)| format!("{n} {:.4}", f / total))
            .collect();
        s += &format!(
            "side stream {} kmol/h from stage {}: {}\n",
            tidy(d.flow),
            d.stage,
            parts.join(", ")
        );
    }
    s += &format!(
        "condenser {} kW, reboiler {} kW\n",
        tidy(p.condenser),
        tidy(p.reboiler)
    );
    if args.rate {
        s += &rate_lines(&col, &d, &p)?;
    }
    if let Some(path) = &args.csv {
        save(path, &crate::table::profile(&names, &p).text())?;
        s += &format!("stage table written to {}\n", path.display());
    }
    if let Some(path) = &args.svg {
        let t: Vec<f64> = p.t.iter().map(|t| t - units::ZERO_CELSIUS).collect();
        save(path, &svg::profile(&names, &p.x, &t, &col.name))?;
        s += &format!("profile written to {}\n", path.display());
    }
    write_out(out, &s)?;
    let short_of = rec_l < col.keys.light_recovery - 1e-3 || rec_h < col.keys.heavy_recovery - 1e-3;
    Ok(if short_of { 3 } else { 0 })
}

/// A component name cut to fit a narrow column.
pub(super) fn short(name: &str) -> String {
    name.chars().take(9).collect()
}

/// Every tray of a simulated column rated against the tower its design sizes.
fn rate_lines(col: &spec::Column, d: &design::Summary, p: &rigorous::Profile) -> Result<String> {
    let ts = &col.trays;
    let mut layout = trays::lay_out(col, d)?.layout;
    let diameter = layout.diameter;
    let loads = trays::stage_loads(&col.mix, p);
    let all: Vec<&trays::Load> = loads.iter().map(|(_, l)| l).collect();
    layout.hole_fraction = ts
        .open
        .or_else(|| trays::open_area_for(&layout, &all, ts.turndown))
        .unwrap_or(0.04);
    let (rated, worst) = trays::rate(&layout, &loads, ts.turndown, ts.system_factor);
    let mut s = format!(
        "trays rated in a {} m tower: {:>6} {:>8} {:>10}\n",
        tidy(diameter),
        "flood",
        "dP Pa",
        "backup mm"
    );
    for (stage, h) in &rated {
        let flag = if Some(*stage) == worst {
            "  nearest flood"
        } else {
            ""
        };
        s += &format!(
            "{:>26} {:>5.0}% {:>8.0} {:>10.0}{flag}\n",
            format!("stage {stage}"),
            h.flood * 100.0,
            h.pressure_drop,
            h.backup * 1000.0
        );
    }
    let problems: usize = rated.iter().map(|(_, h)| h.problems().len()).sum();
    if problems > 0 {
        s += &format!(
            "check: {} on the rated trays\n",
            plural(problems, "hydraulic problem")
        );
    }
    Ok(s)
}
