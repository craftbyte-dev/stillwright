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

pub(super) fn point(args: &PointArgs, bubble: bool, out: &mut dyn Write) -> Result<u8> {
    let (comps, z) = parse_mixture(&args.mixture)?;
    let mix = mixture(comps, args.ideal);
    let e = match (&args.pressure, &args.temperature, bubble) {
        (_, Some(t), true) => mix.bubble_p(&z, units::temperature(t)?)?,
        (_, Some(t), false) => mix.dew_p(&z, units::temperature(t)?)?,
        (p, None, true) => mix.bubble_t(&z, units::pressure(p.as_deref().unwrap_or("1 atm"))?)?,
        (p, None, false) => mix.dew_t(&z, units::pressure(p.as_deref().unwrap_or("1 atm"))?)?,
    };
    let mut s = format!(
        "{} point {:.2} C at {} kPa\n{:<15} {:>8} {:>8} {:>8}\n",
        if bubble { "bubble" } else { "dew" },
        e.t - units::ZERO_CELSIUS,
        tidy(e.p),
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
