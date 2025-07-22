//! The batch still command.

use super::*;

pub(super) fn batch_command(args: &BatchArgs, out: &mut dyn Write) -> Result<u8> {
    let mix = mixture(
        component::find_all(&[&args.light, &args.heavy])?,
        args.ideal,
    );
    let curve = mccabe::Curve {
        mix: &mix,
        p: units::pressure(&args.pressure)?,
    };
    let charge = units::amount(&args.charge)?;
    let boilup = units::molar_flow(&args.boilup)?;
    let (run, how) = match args.mode {
        BatchMode::Simple => (
            batch::rayleigh(&curve, charge, args.x0, args.until)?,
            "simple distillation".to_string(),
        ),
        BatchMode::Reflux => (
            batch::constant_reflux(
                &curve,
                charge,
                args.x0,
                args.until,
                args.stages,
                args.reflux,
            )?,
            format!(
                "{} stages at a reflux of {}",
                args.stages,
                tidy(args.reflux)
            ),
        ),
        BatchMode::Composition => {
            let xd = args.xd.ok_or_else(|| {
                Error::spec("a constant composition run needs the distillate fraction, --xd")
            })?;
            (
                batch::constant_composition(&curve, charge, args.x0, args.until, args.stages, xd)?,
                format!(
                    "{} stages holding the distillate at {}",
                    args.stages,
                    tidy(xd)
                ),
            )
        }
    };
    let mut s = format!(
        "{} from {}: {}, charge {} kmol at {}\n",
        mix.components[0].name,
        mix.components[1].name,
        how,
        tidy(charge),
        tidy(args.x0)
    );
    s += &format!(
        "{:>10} {:>9} {:>12} {:>8}\n",
        "still kmol", "x still", "x distillate", "reflux"
    );
    for p in run.points.iter().step_by(4) {
        s += &format!(
            "{:>10.3} {:>9.4} {:>12.4} {:>8.3}\n",
            p.still, p.x_still, p.x_distillate, p.reflux
        );
    }
    let end = run.last();
    s += &format!(
        "distillate {} kmol at an average {:.4}; {} kmol left at {}\n",
        tidy(run.distillate),
        run.x_distillate,
        tidy(end.still),
        tidy(end.x_still)
    );
    s += &format!(
        "{} kmol boiled: {:.2} h at {} kmol/h\n",
        tidy(run.boiled),
        run.boiled / boilup,
        tidy(boilup)
    );
    if let Some(path) = &args.svg {
        let title = format!(
            "{} from {}: {how}",
            mix.components[0].name, mix.components[1].name
        );
        save(
            path,
            &svg::batch(&run, charge, &mix.components[0].name, &title),
        )?;
        s += &format!("run drawn to {}\n", path.display());
    }
    write_out(out, &s)?;
    Ok(0)
}
