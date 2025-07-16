//! Commands about equilibrium: components, bubble and dew points, residue curve maps.

use super::*;

pub(super) fn component_table(all: &[Component]) -> String {
    let mut s = format!(
        "{:<15} {:<8} {:>8} {:>9} {:>8} {:>8}\n",
        "component", "formula", "M", "nbp C", "Tc C", "Pc bar"
    );
    for c in all {
        s += &format!(
            "{:<15} {:<8} {:>8.2} {:>9.1} {:>8.1} {:>8.2}\n",
            c.name,
            c.formula,
            c.molar_mass,
            c.normal_boiling_point() - units::ZERO_CELSIUS,
            c.tc - units::ZERO_CELSIUS,
            c.pc / 100.0
        );
    }
    s
}

pub(super) fn component_card(c: &Component) -> String {
    let a = &c.antoine;
    let rows = [
        ("formula", c.formula.clone()),
        ("molar mass", format!("{} kg/kmol", tidy(c.molar_mass))),
        (
            "normal boiling point",
            format!("{:.2} C", c.normal_boiling_point() - units::ZERO_CELSIUS),
        ),
        (
            "Antoine (mmHg, C)",
            format!(
                "A {} B {} C {}, fitted {} to {} C",
                a.a, a.b, a.c, a.t_min, a.t_max
            ),
        ),
        (
            "critical point",
            format!(
                "{:.2} C, {} bar",
                c.tc - units::ZERO_CELSIUS,
                tidy(c.pc / 100.0)
            ),
        ),
        (
            "second fit",
            match c.antoine_high {
                Some(h) => format!(
                    "A {} B {} C {}, fitted {} to {} C",
                    h.a, h.b, h.c, h.t_min, h.t_max
                ),
                None => "none".to_string(),
            },
        ),
        ("acentric factor", tidy(c.omega)),
        (
            "heat of vaporisation",
            format!("{} kJ/mol at the nbp", tidy(c.hvap / 1000.0)),
        ),
        (
            "heat capacity",
            format!(
                "{} liquid, {} ideal gas J/(mol K)",
                tidy(c.cp_liquid),
                tidy(c.cp_vapour)
            ),
        ),
        ("liquid density", format!("{} kg/m3", tidy(c.density))),
        ("liquid viscosity", format!("{} mPa s", tidy(c.viscosity))),
        (
            "surface tension",
            format!("{} mN/m", tidy(c.surface_tension)),
        ),
    ];
    let mut s = format!("{}\n", c.name);
    for (k, v) in rows {
        s += &format!("  {k:<22} {v}\n");
    }
    s
}

pub(super) fn point(
    args: &PointArgs,
    bubble: bool,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let (comps, z) = parse_mixture(&args.mixture)?;
    let mix = mixture(comps, args.ideal);
    let e = match (&args.pressure, &args.temperature, bubble) {
        (_, Some(t), true) => mix.bubble_p(&z, units::temperature(t)?)?,
        (_, Some(t), false) => mix.dew_p(&z, units::temperature(t)?)?,
        (p, None, true) => mix.bubble_t(&z, units::pressure(p.as_deref().unwrap_or("1 atm"))?)?,
        (p, None, false) => mix.dew_t(&z, units::pressure(p.as_deref().unwrap_or("1 atm"))?)?,
    };
    let mut s = format!(
        "{} point {} at {}\n{:<15} {:>8} {:>8} {:>8}\n",
        if bubble { "bubble" } else { "dew" },
        sys.temperature(e.t, 2),
        sys.pressure(e.p),
        "component",
        "x",
        "y",
        "K"
    );
    for ((c, (x, y)), k) in mix.components.iter().zip(e.x.iter().zip(&e.y)).zip(e.k()) {
        s += &format!("{:<15} {:>8.4} {:>8.4} {:>8.4}\n", c.name, x, y, k);
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn residue_command(
    what: &[String],
    pressure: Option<&str>,
    seeds: usize,
    drawing: Option<&std::path::Path>,
    out: &mut dyn Write,
) -> Result<u8> {
    let (mix, p) = match what {
        [file] if file.ends_with(".toml") => {
            let col = spec::load(std::path::Path::new(file))?;
            if col.mix.len() < 3 {
                return Err(Error::spec("a residue curve map needs three components"));
            }
            let mix = col.mix.reordered(&[0, 1, 2]);
            let p = match pressure {
                Some(t) => units::pressure(t)?,
                None => col.p,
            };
            (mix, p)
        }
        [a, b, c] => (
            Mixture::with_builtin(component::find_all(&[a, b, c])?),
            units::pressure(pressure.unwrap_or("1 atm"))?,
        ),
        _ => return Err(Error::spec("give three components or one column file")),
    };
    let curves = residue::map(&mix, p, seeds)?;
    let (light, heavy) = residue::nodes(&curves);
    let names: Vec<String> = mix.components.iter().map(|c| c.name.clone()).collect();
    let describe = |x: &[f64]| -> String {
        let parts: Vec<String> = x
            .iter()
            .zip(&names)
            .filter(|(v, _)| **v > 1e-3)
            .map(|(v, n)| format!("{n} {v:.3}"))
            .collect();
        parts.join(", ")
    };
    let mut s = format!(
        "{} at {} kPa, {} liquid: {} curves\n",
        names.join(", "),
        tidy(p),
        mix.activity.name(),
        curves.len()
    );
    for (title, list) in [("lightest", &light), ("heaviest", &heavy)] {
        for (n, count) in list {
            s += &format!(
                "{title} {:.2} C: {} ({} curves)\n",
                n.t - units::ZERO_CELSIUS,
                describe(&n.x),
                count
            );
        }
    }
    if let Some(path) = drawing {
        let paths: Vec<Vec<Vec<f64>>> = curves.iter().map(|c| c.points.clone()).collect();
        let ends: Vec<Vec<f64>> = light
            .iter()
            .chain(&heavy)
            .map(|(n, _)| n.x.clone())
            .collect();
        let title = format!("residue curves at {} kPa", tidy(p));
        save(path, &svg::triangle(&names, &paths, &ends, &title))?;
        s += &format!("map written to {}\n", path.display());
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn vle_points(curve: &[crate::vle::Equilibrium]) -> Vec<svg::VlePoint> {
    curve
        .iter()
        .map(|e| (e.x[0], e.y[0], e.t - units::ZERO_CELSIUS))
        .collect()
}

pub(super) fn vle_command(args: &VleArgs, _sys: units::System, out: &mut dyn Write) -> Result<u8> {
    let VleArgs {
        light,
        heavy,
        pressure,
        points,
        ideal,
        svg: drawing,
        xy,
    } = args.clone();
    let mix = mixture(component::find_all(&[&light, &heavy])?, ideal);
    let p = units::pressure(&pressure)?;
    let mut s = format!(
        "{} and {} at {} kPa, {} liquid\n{:>8} {:>8} {:>9} {:>8}\n",
        mix.components[0].name,
        mix.components[1].name,
        tidy(p),
        mix.activity.name(),
        "x",
        "y",
        "T C",
        "alpha"
    );
    let curve = mix.txy(p, points)?;
    if let Some(path) = &drawing {
        let pts = equilibrium::vle_points(&mix.txy(p, 51)?);
        let title = format!(
            "{} and {} at {} kPa",
            mix.components[0].name,
            mix.components[1].name,
            tidy(p)
        );
        let text = if xy {
            svg::xy(&pts, &[], &mix.components[0].name, &title)
        } else {
            svg::txy(&pts, &mix.components[0].name, &title)
        };
        save(path, &text)?;
    }
    for e in curve {
        s += &format!(
            "{:>8.4} {:>8.4} {:>9.2} {:>8.3}\n",
            e.x[0],
            e.y[0],
            e.t - units::ZERO_CELSIUS,
            mix.alpha(0, 1, &e.x, e.t, e.p)
        );
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn azeotrope_command(
    args: &AzeotropeArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let AzeotropeArgs {
        first,
        second,
        pressure,
    } = args.clone();
    let mix = Mixture::with_builtin(component::find_all(&[&first, &second])?);
    let (a, b) = (&mix.components[0].name, &mix.components[1].name);
    let mut s = format!("{a} and {b}, {} liquid\n", mix.activity.name());
    for text in &pressure {
        let p = units::pressure(text)?;
        let found = azeotrope::find(&mix, p)?;
        if found.is_empty() {
            let (alpha, x) = azeotrope::tightest(&mix, p)?;
            s += &format!(
                "{}: no azeotrope; the volatility is tightest at {alpha:.3} near x {x:.3}{}\n",
                sys.pressure(p),
                if azeotrope::is_pinched(alpha) {
                    ", a pinch"
                } else {
                    ""
                }
            );
        }
        for z in found {
            s += &format!(
                "{}: {} azeotrope at {:.4} {a}, {}\n",
                sys.pressure(p),
                z.kind.describe(),
                z.x,
                sys.temperature(z.t, 2)
            );
        }
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn flash_command(
    args: &FlashArgs,
    sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let FlashArgs {
        feed,
        pressure,
        temperature,
        fraction,
        from,
        ideal,
    } = args.clone();
    let (comps, z) = parse_mixture(&feed)?;
    let mix = mixture(comps, ideal);
    let p = units::pressure(&pressure)?;
    let f = match (temperature, fraction) {
        (Some(t), _) if from.is_some() => {
            let upstream = units::pressure(from.as_deref().unwrap_or_default())?;
            let h = thermo::feed(&mix, &z, units::temperature(&t)?, upstream)?;
            thermo::adiabatic(&mix, &z, h, p)?
        }
        (Some(t), _) => flash::isothermal(&mix, &z, units::temperature(&t)?, p)?,
        (None, Some(beta)) => flash::at_fraction(&mix, &z, beta, p)?,
        (None, None) => unreachable!("clap requires one of them"),
    };
    let mut s = format!(
        "{} at {} and {}, vapour fraction {:.4}\n{:<15} {:>8} {:>8} {:>8}\n",
        f.phase.describe(),
        sys.temperature(f.t, 2),
        sys.pressure(f.p),
        f.vapour_fraction,
        "component",
        "feed",
        "liquid",
        "vapour"
    );
    for (i, c) in mix.components.iter().enumerate() {
        s += &format!(
            "{:<15} {:>8.4} {:>8.4} {:>8.4}\n",
            c.name, z[i], f.x[i], f.y[i]
        );
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn feed_command(args: &FeedArgs, sys: units::System, out: &mut dyn Write) -> Result<u8> {
    let FeedArgs {
        feed,
        pressure,
        temperature,
        ideal,
    } = args.clone();
    let (comps, z) = parse_mixture(&feed)?;
    let mix = mixture(comps, ideal);
    let p = units::pressure(&pressure)?;
    let bubble = mix.bubble_t(&z, p)?;
    let dew = mix.dew_t(&z, p)?;
    let state = match temperature {
        Some(t) => thermo::FeedState::Temperature(units::temperature(&t)?),
        None => thermo::FeedState::Q(1.0),
    };
    let q = thermo::q_value(&mix, &z, p, state)?;
    let s = format!(
        "bubble point {}, dew point {} at {}\nq {:.4} ({})\n",
        sys.temperature(bubble.t, 2),
        sys.temperature(dew.t, 2),
        sys.pressure(p),
        q,
        describe_q(q)
    );
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn fit_command(args: &FitArgs, sys: units::System, out: &mut dyn Write) -> Result<u8> {
    let FitArgs {
        first,
        second,
        data,
        model,
        pressure,
        svg: drawing,
    } = args.clone();
    let comps = component::find_all(&[&first, &second])?;
    let text = std::fs::read_to_string(&data).map_err(|e| Error::io(&data, e))?;
    let points = fit::parse_csv(&text)?;
    let p = units::pressure(&pressure)?;
    let m = match model {
        FitModel::Margules => fit::Model::Margules,
        FitModel::VanLaar => fit::Model::VanLaar,
        FitModel::Wilson => fit::Model::Wilson,
    };
    let f = fit::fit(&comps, &points, p, m)?;
    let constants = match &f.activity {
        crate::activity::Activity::Margules { a12, a21 }
        | crate::activity::Activity::VanLaar { a12, a21 } => {
            format!("a12 = {a12:.4}, a21 = {a21:.4}")
        }
        crate::activity::Activity::Wilson { a } => {
            format!("a12 = {:.2} K, a21 = {:.2} K", a[0][1], a[1][0])
        }
        other => other.name().to_string(),
    };
    let mut s = format!(
        "{} and {}: {} from {} points at {} kPa\n{}\n",
        comps[0].name,
        comps[1].name,
        f.activity.name(),
        points.len(),
        tidy(p),
        constants
    );
    s += &format!("vapour fraction off by {:.4} on average", f.rms_y);
    if let Some(t) = f.rms_t {
        s += &format!(", temperature by {t:.2} K");
    }
    s += "\n";
    let mix = Mixture::new(comps, f.activity.clone())?;
    if let Some(path) = &drawing {
        let pts = equilibrium::vle_points(&mix.txy(p, 51)?);
        let measured: Vec<(f64, f64)> = points.iter().map(|d| (d.x, d.y)).collect();
        let title = format!("{} fitted to {} points", f.activity.name(), points.len());
        save(
            path,
            &svg::xy(&pts, &measured, &mix.components[0].name, &title),
        )?;
    }
    for z in azeotrope::find(&mix, p)? {
        s += &format!(
            "{} azeotrope at {:.4}, {}\n",
            z.kind.describe(),
            z.x,
            sys.temperature(z.t, 2)
        );
    }
    write_out(out, &s)?;
    Ok(0)
}

pub(super) fn swing_command(
    args: &SwingArgs,
    _sys: units::System,
    out: &mut dyn Write,
) -> Result<u8> {
    let SwingArgs {
        light,
        heavy,
        zf,
        pressures,
        light_purity,
        heavy_leak,
    } = args.clone();
    let mix = Mixture::with_builtin(component::find_all(&[&light, &heavy])?);
    let [a, b] = pressures.as_slice() else {
        return Err(Error::spec(
            "give exactly two pressures, as in --pressures \"1 atm,10 bar\"",
        ));
    };
    let (a, b) = (units::pressure(a)?, units::pressure(b)?);
    let products = swing::Products {
        light: light_purity,
        heavy: heavy_leak,
        ..swing::Products::default()
    };
    let w = swing::evaluate(&mix, zf, a, b, products)?;
    let (l, h) = (&mix.components[0].name, &mix.components[1].name);
    let mut s = format!(
        "{l} and {h}: the azeotrope sits at {:.4} at {} kPa and {:.4} at {} kPa\n",
        w.azeotrope_first,
        tidy(w.p_first),
        w.azeotrope_second,
        tidy(w.p_second)
    );
    s += &format!(
        "first column at {} kPa takes the feed: {h} out of the bottoms, distillate at {:.4}\n",
        tidy(w.p_first),
        w.xd_first
    );
    s += &format!(
        "second column at {} kPa: {l} out of the bottoms, distillate at {:.4} back to the first\n",
        tidy(w.p_second),
        w.xd_second
    );
    s += &format!(
        "per kmol of feed: {:.3} {h} product, {:.3} {l} product, {:.3} between the columns and {:.3} recycled\n",
        w.heavy_product, w.light_product, w.transfer, w.recycle
    );
    write_out(out, &s)?;
    Ok(0)
}
