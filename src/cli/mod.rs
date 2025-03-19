//! The command line: parse the arguments, run one command, write to the given output.
//!
//! Exit codes: 0 for an answer, 2 for an error, 3 when a check found something to look at.

use std::io::Write;

use clap::{Parser, Subcommand};

use crate::component::{self, Component};
use crate::error::{Error, Result};
use crate::units;

#[derive(Parser, Debug)]
#[command(
    name = "stillwright",
    version,
    about = "Distillation column design calculations"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Convert a quantity into another unit, as in: convert "80 C" F
    Convert {
        /// The quantity with its unit
        quantity: String,
        /// The unit to express it in
        unit: String,
    },
    /// List the components in the built in library
    Components {
        /// Show one component in full instead of the table
        name: Option<String>,
    },
}

/// Run the command line on `args` (program name first) and write the answer to `out`.
pub fn run(args: &[String], out: &mut dyn Write) -> Result<u8> {
    let cli = match Cli::try_parse_from(args) {
        Ok(cli) => cli,
        Err(e) => {
            use clap::error::ErrorKind;
            let text = e.render().to_string();
            return match e.kind() {
                ErrorKind::DisplayHelp | ErrorKind::DisplayVersion => {
                    write_out(out, &text)?;
                    Ok(0)
                }
                _ => Err(Error::Parse {
                    what: "the command line",
                    text: text.trim_end().to_string(),
                }),
            };
        }
    };
    match cli.command {
        Command::Convert { quantity, unit } => {
            let value = units::convert(&quantity, &unit)?;
            write_out(out, &format!("{} {}\n", tidy(value), unit))?;
            Ok(0)
        }
        Command::Components { name } => {
            let text = match name {
                Some(n) => component_card(&component::find(&n)?),
                None => component_table(&component::library()),
            };
            write_out(out, &text)?;
            Ok(0)
        }
    }
}

fn component_table(all: &[Component]) -> String {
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

fn component_card(c: &Component) -> String {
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

/// Write text to the output, turning a broken pipe into an error rather than a panic.
pub(crate) fn write_out(out: &mut dyn Write, text: &str) -> Result<()> {
    out.write_all(text.as_bytes())
        .map_err(|e| Error::io("standard output", e))
}

/// A number printed with about six significant figures and no trailing zeros.
pub fn tidy(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{}", if v == 0.0 { 0.0 } else { v });
    }
    let digits = (6 - 1 - v.abs().log10().floor() as i32).clamp(0, 12) as usize;
    let s = format!("{v:.digits$}");
    let s = if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    };
    if s == "-0" {
        "0".to_string()
    } else {
        s
    }
}
