//! The command line: parse the arguments, run one command, write to the given output.
//!
//! Exit codes: 0 for an answer, 2 for an error, 3 when a check found something to look at.

use std::io::Write;

use clap::{Parser, Subcommand};

use crate::azeotrope;
use crate::batch;
use crate::check;
use crate::component::{self, Component};
use crate::cost;
use crate::design;
use crate::efficiency;
use crate::energy;
use crate::error::{Error, Result};
use crate::fit;
use crate::flash;
use crate::mccabe;
use crate::packing;
use crate::pressure;
use crate::report;
use crate::residue;
use crate::rigorous;
use crate::shortcut;
use crate::spec;
pub use crate::spec::{parse_reflux, Reflux};
use crate::svg;
use crate::swing;
use crate::thermo;
use crate::trays;
use crate::units;
use crate::utilities;
use crate::vle::Mixture;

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
    /// Bubble point of a liquid, as in: bubble benzene=0.4 toluene=0.6 --pressure 1atm
    Bubble(PointArgs),
    /// Dew point of a vapour, given the same way as a bubble point
    Dew(PointArgs),
    /// The T-x-y table of a binary at one pressure
    Vle {
        /// The lighter component, whose fractions are printed
        light: String,
        /// The heavier component
        heavy: String,
        /// Column pressure
        #[arg(long, short, default_value = "1 atm")]
        pressure: String,
        /// How many liquid fractions from 0 to 1
        #[arg(long, default_value_t = 11)]
        points: usize,
        /// Use Raoult's law even for a pair with a built in model
        #[arg(long)]
        ideal: bool,
        /// Draw the diagram into this SVG file
        #[arg(long)]
        svg: Option<std::path::PathBuf>,
        /// Draw the x-y diagram rather than T-x-y
        #[arg(long, requires = "svg")]
        xy: bool,
    },
    /// Azeotropes of a binary, at one or more pressures
    Azeotrope {
        first: String,
        second: String,
        /// Pressures to look at, separated by commas
        #[arg(long, short, default_value = "1 atm", value_delimiter = ',')]
        pressure: Vec<String>,
    },
    /// Flash a feed at a temperature, or to a vapour fraction, at one pressure
    Flash {
        /// Components and fractions, as name=fraction
        #[arg(required = true)]
        feed: Vec<String>,
        /// Flash pressure
        #[arg(long, short, default_value = "1 atm")]
        pressure: String,
        /// Flash temperature
        #[arg(long, short, required_unless_present = "fraction")]
        temperature: Option<String>,
        /// Vapour fraction to reach instead of a temperature
        #[arg(long, short, conflicts_with = "temperature")]
        fraction: Option<f64>,
        /// Treat the temperature as upstream of a valve at this pressure and flash across it
        #[arg(long, requires = "temperature")]
        from: Option<String>,
        /// Use Raoult's law even for a pair with a built in model
        #[arg(long)]
        ideal: bool,
    },
    /// The bubble and dew points and q value of a feed at the column pressure
    Feed {
        /// Components and fractions, as name=fraction
        #[arg(required = true)]
        feed: Vec<String>,
        /// Column pressure
        #[arg(long, short, default_value = "1 atm")]
        pressure: String,
        /// Feed temperature; a saturated liquid if left out
        #[arg(long, short)]
        temperature: Option<String>,
        /// Use Raoult's law even for a pair with a built in model
        #[arg(long)]
        ideal: bool,
    },
    /// McCabe Thiele stages for a binary column
    Mccabe(McCabeArgs),
    /// Fenske, Underwood, Gilliland and Kirkbride for a multicomponent column
    Shortcut(ShortcutArgs),
    /// Design the column in a description file
    Design {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Print every McCabe Thiele stage of a binary
        #[arg(long)]
        steps: bool,
    },
    /// Size sieve trays for the column in a description file
    Trays {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Tray spacing
        #[arg(long, default_value = "600 mm")]
        spacing: String,
        /// Fraction of flood to design to
        #[arg(long, default_value_t = 0.8)]
        flood: f64,
        /// System factor for foaming, 1 for a non foaming system
        #[arg(long, default_value_t = 1.0)]
        system_factor: f64,
        /// Share of the design loads the trays must still handle without weeping
        #[arg(long, default_value_t = 0.7)]
        turndown: f64,
        /// Outlet weir height
        #[arg(long, default_value = "50 mm")]
        weir: String,
        /// Hole diameter
        #[arg(long, default_value = "5 mm")]
        hole: String,
        /// Hole area as a share of the active area; chosen to stop weeping if left out
        #[arg(long)]
        open: Option<f64>,
        /// Overall tray efficiency; O'Connell's if left out
        #[arg(long)]
        efficiency: Option<f64>,
    },
    /// Choose the operating pressure for the column in a description file
    Pressure {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Cooling medium supply temperature
        #[arg(long, default_value = "30 C")]
        coolant: String,
        /// Temperature approach in the condenser, kelvin
        #[arg(long, default_value_t = 10.0)]
        approach: f64,
        /// Pressure drop per real tray
        #[arg(long, default_value = "0.7 kPa")]
        tray_drop: String,
        /// Real trays; estimated from the stages at 60% efficiency if left out
        #[arg(long)]
        trays: Option<usize>,
        /// Hottest the bottoms may boil
        #[arg(long)]
        max_bottom: Option<String>,
    },
    /// Cooling water, steam and their yearly cost for the column in a description file
    Utilities {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Price of a tonne of steam
        #[arg(long, default_value_t = 25.0)]
        steam_price: f64,
        /// Price of a cubic metre of cooling water
        #[arg(long, default_value_t = 0.05)]
        water_price: f64,
        /// Hours run in a year
        #[arg(long, default_value_t = 8000.0)]
        hours: f64,
        /// Cooling water supply temperature
        #[arg(long, default_value = "30 C")]
        water_in: String,
    },
    /// Size a packed column for the column in a description file
    Packing {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// The packing, by a fragment of its catalogue name; "list" prints the catalogue
        #[arg(long, default_value = "pall 38")]
        packing: String,
        /// Fraction of flood to design to
        #[arg(long, default_value_t = 0.7)]
        flood: f64,
    },
    /// Simulate the column stage by stage, starting from its design
    Rigorous(RigorousArgs),
    /// Batch distillation of a binary charge
    Batch(BatchArgs),
    /// Pressure swing distillation across a pressure sensitive azeotrope
    Swing {
        light: String,
        heavy: String,
        /// Light fraction of the feed
        #[arg(long)]
        zf: f64,
        /// The two pressures, separated by a comma
        #[arg(long, value_delimiter = ',', default_value = "1 atm,10 bar")]
        pressures: Vec<String>,
        /// Light fraction of the light product
        #[arg(long, default_value_t = 0.995)]
        light_purity: f64,
        /// Light fraction left in the heavy product
        #[arg(long, default_value_t = 0.001)]
        heavy_leak: f64,
    },
    /// Fit activity coefficient constants of a binary to measured data
    Fit {
        first: String,
        second: String,
        /// CSV with columns x, y and optionally t in C
        data: std::path::PathBuf,
        /// The model to fit
        #[arg(long, value_enum, default_value_t = FitModel::VanLaar)]
        model: FitModel,
        /// Pressure of the measurements
        #[arg(long, short, default_value = "1 atm")]
        pressure: String,
        /// Draw the fitted x-y curve over the data into this SVG file
        #[arg(long)]
        svg: Option<std::path::PathBuf>,
    },
    /// The residue curve map of a ternary: three component names or a column file
    Residue {
        /// Three components, or one TOML column description whose first three are used
        #[arg(required = true, num_args = 1..=3)]
        what: Vec<String>,
        /// Pressure; the column file's if one is given
        #[arg(long, short)]
        pressure: Option<String>,
        /// Seeds along each side of the triangle
        #[arg(long, default_value_t = 6)]
        seeds: usize,
        /// Draw the map into this SVG file
        #[arg(long)]
        svg: Option<std::path::PathBuf>,
    },
    /// What the column costs to build and to run
    Cost {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Installed price of a kilogram of fabricated vessel
        #[arg(long, default_value_t = 12.0)]
        vessel_price: f64,
        /// Fraction of the capital charged each year
        #[arg(long, default_value_t = 0.2)]
        capital_charge: f64,
        /// Price of a tonne of steam
        #[arg(long, default_value_t = 25.0)]
        steam_price: f64,
    },
    /// Find the reflux that costs least per year, capital and utilities together
    Optimise {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Smallest multiple of the minimum reflux to try
        #[arg(long, default_value_t = 1.05)]
        from: f64,
        /// Largest multiple of the minimum reflux to try
        #[arg(long, default_value_t = 2.0)]
        to: f64,
        /// How many refluxes to try
        #[arg(long, default_value_t = 12)]
        steps: usize,
        /// Fraction of the capital charged each year
        #[arg(long, default_value_t = 0.2)]
        capital_charge: f64,
        /// Price of a tonne of steam
        #[arg(long, default_value_t = 25.0)]
        steam_price: f64,
    },
    /// Write a Markdown design report for a column description
    Report {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Write the report here instead of printing it
        #[arg(long, short)]
        output: Option<std::path::PathBuf>,
    },
    /// Review a column description and its design for things worth a second look
    Check {
        /// The column description, a TOML file
        file: std::path::PathBuf,
    },
    /// Read a column description and summarise it
    Info {
        /// The column description, a TOML file
        file: std::path::PathBuf,
    },
}

#[derive(clap::Args, Debug)]
struct RigorousArgs {
    /// The column description, a TOML file
    file: std::path::PathBuf,
    /// Stages including the condenser and reboiler; the design's stages plus the condenser
    #[arg(long)]
    stages: Option<usize>,
    /// Feed stage counted from the condenser; the design's feed stage if left out
    #[arg(long)]
    feed_stage: Option<usize>,
    /// Distillate flow; the design's if left out
    #[arg(long)]
    distillate: Option<String>,
    /// Reflux ratio L/D; the design's if left out
    #[arg(long)]
    reflux: Option<f64>,
    /// Pressure drop per stage
    #[arg(long, default_value = "0.7 kPa")]
    stage_drop: String,
    /// Keep the molar flows constant instead of balancing energy on every stage
    #[arg(long, conflicts_with = "meet")]
    constant_overflow: bool,
    /// Adjust the reflux and distillate until both key recoveries are met
    #[arg(long)]
    meet: bool,
    /// Draw the profile into this SVG file
    #[arg(long)]
    svg: Option<std::path::PathBuf>,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
enum FitModel {
    Margules,
    VanLaar,
    Wilson,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
enum BatchMode {
    /// A still with no column
    Simple,
    /// A column at constant reflux
    Reflux,
    /// A column holding the distillate composition
    Composition,
}

#[derive(clap::Args, Debug)]
struct BatchArgs {
    /// The lighter component
    light: String,
    /// The heavier component
    heavy: String,
    /// The charge
    #[arg(long, default_value = "100 kmol")]
    charge: String,
    /// Light fraction of the charge
    #[arg(long)]
    x0: f64,
    /// Light fraction of the still when the run stops
    #[arg(long)]
    until: f64,
    /// How the still is run
    #[arg(long, value_enum, default_value_t = BatchMode::Simple)]
    mode: BatchMode,
    /// Equilibrium stages including the still
    #[arg(long, default_value_t = 5)]
    stages: usize,
    /// Reflux ratio for a constant reflux run
    #[arg(long, default_value_t = 3.0)]
    reflux: f64,
    /// Distillate fraction for a constant composition run
    #[arg(long)]
    xd: Option<f64>,
    /// Vapour boiled up in the still, to time the run
    #[arg(long, default_value = "20 kmol/h")]
    boilup: String,
    /// Pressure
    #[arg(long, short, default_value = "1 atm")]
    pressure: String,
    /// Use Raoult's law even for a pair with a built in model
    #[arg(long)]
    ideal: bool,
}

#[derive(clap::Args, Debug)]
struct ShortcutArgs {
    /// Components and their feed flows in kmol/h, as name=flow
    #[arg(required = true)]
    feed: Vec<String>,
    /// The light key
    #[arg(long)]
    light: String,
    /// The heavy key
    #[arg(long)]
    heavy: String,
    /// Fraction of the light key recovered in the distillate
    #[arg(long, default_value_t = 0.99)]
    recovery: f64,
    /// Fraction of the heavy key recovered in the bottoms; the same as the light if left out
    #[arg(long)]
    heavy_recovery: Option<f64>,
    /// Reflux ratio L/D, or a multiple of the minimum written with an x, as in 1.3x
    #[arg(long, short, default_value = "1.3x")]
    reflux: String,
    /// Feed q value; a saturated liquid if neither this nor a feed temperature is given
    #[arg(long, conflicts_with = "feed_temperature")]
    q: Option<f64>,
    /// Feed temperature at the column pressure
    #[arg(long)]
    feed_temperature: Option<String>,
    /// Column pressure
    #[arg(long, short, default_value = "1 atm")]
    pressure: String,
    /// Use Raoult's law even for a pair with a built in model
    #[arg(long)]
    ideal: bool,
}

#[derive(clap::Args, Debug)]
struct McCabeArgs {
    /// The lighter component
    light: String,
    /// The heavier component
    heavy: String,
    /// Feed fraction of the lighter component
    #[arg(long)]
    zf: f64,
    /// Distillate fraction of the lighter component
    #[arg(long)]
    xd: f64,
    /// Bottoms fraction of the lighter component
    #[arg(long)]
    xb: f64,
    /// Reflux ratio L/D, or a multiple of the minimum written with an x, as in 1.3x
    #[arg(long, short, default_value = "1.3x")]
    reflux: String,
    /// Feed flow
    #[arg(long, default_value = "100 kmol/h")]
    feed: String,
    /// Feed q value; a saturated liquid if neither this nor a feed temperature is given
    #[arg(long, conflicts_with = "feed_temperature")]
    q: Option<f64>,
    /// Feed temperature at the column pressure
    #[arg(long)]
    feed_temperature: Option<String>,
    /// Column pressure
    #[arg(long, short, default_value = "1 atm")]
    pressure: String,
    /// Murphree vapour efficiency of every stage
    #[arg(long, default_value_t = 1.0)]
    murphree: f64,
    /// Print every stage
    #[arg(long)]
    steps: bool,
    /// Strip with live steam (the heavy component) instead of a reboiler
    #[arg(long, conflicts_with = "side_draw")]
    open_steam: bool,
    /// Draw this much saturated liquid from the rectifying section
    #[arg(long, requires = "side_x")]
    side_draw: Option<String>,
    /// Light fraction of the side stream
    #[arg(long, requires = "side_draw")]
    side_x: Option<f64>,
    /// Draw the McCabe Thiele diagram into this SVG file
    #[arg(long)]
    svg: Option<std::path::PathBuf>,
    /// Use Raoult's law even for a pair with a built in model
    #[arg(long)]
    ideal: bool,
}

#[derive(clap::Args, Debug)]
struct PointArgs {
    /// Components and fractions, as name=fraction; fractions are scaled to sum to one
    #[arg(required = true)]
    mixture: Vec<String>,
    /// Find the temperature at this pressure
    #[arg(long, short, conflicts_with = "temperature")]
    pressure: Option<String>,
    /// Find the pressure at this temperature
    #[arg(long, short)]
    temperature: Option<String>,
    /// Use Raoult's law even for a pair with a built in model
    #[arg(long)]
    ideal: bool,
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
        Command::Bubble(args) => point(&args, true, out),
        Command::Dew(args) => point(&args, false, out),
        Command::Vle {
            light,
            heavy,
            pressure,
            points,
            ideal,
            svg: drawing,
            xy,
        } => {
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
                let pts = vle_points(&mix.txy(p, 51)?);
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
        Command::Azeotrope {
            first,
            second,
            pressure,
        } => {
            let mix = Mixture::with_builtin(component::find_all(&[&first, &second])?);
            let (a, b) = (&mix.components[0].name, &mix.components[1].name);
            let mut s = format!("{a} and {b}, {} liquid\n", mix.activity.name());
            for text in &pressure {
                let p = units::pressure(text)?;
                let found = azeotrope::find(&mix, p)?;
                if found.is_empty() {
                    let (alpha, x) = azeotrope::tightest(&mix, p)?;
                    s += &format!(
                        "{} kPa: no azeotrope; the volatility is tightest at {alpha:.3} near x {x:.3}{}\n",
                        tidy(p),
                        if azeotrope::is_pinched(alpha) { ", a pinch" } else { "" }
                    );
                }
                for z in found {
                    s += &format!(
                        "{} kPa: {} azeotrope at {:.4} {a}, {:.2} C\n",
                        tidy(p),
                        z.kind.describe(),
                        z.x,
                        z.t - units::ZERO_CELSIUS
                    );
                }
            }
            write_out(out, &s)?;
            Ok(0)
        }
        Command::Flash {
            feed,
            pressure,
            temperature,
            fraction,
            from,
            ideal,
        } => {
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
                "{} at {:.2} C and {} kPa, vapour fraction {:.4}\n{:<15} {:>8} {:>8} {:>8}\n",
                f.phase.describe(),
                f.t - units::ZERO_CELSIUS,
                tidy(f.p),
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
        Command::Feed {
            feed,
            pressure,
            temperature,
            ideal,
        } => {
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
            let c = |t: f64| t - units::ZERO_CELSIUS;
            let s = format!(
                "bubble point {:.2} C, dew point {:.2} C at {} kPa\nq {:.4} ({})\n",
                c(bubble.t),
                c(dew.t),
                tidy(p),
                q,
                describe_q(q)
            );
            write_out(out, &s)?;
            Ok(0)
        }
        Command::Mccabe(args) => mccabe_command(&args, out),
        Command::Shortcut(args) => shortcut_command(&args, out),
        Command::Rigorous(args) => rigorous_command(&args, out),
        Command::Batch(args) => batch_command(&args, out),
        Command::Swing {
            light,
            heavy,
            zf,
            pressures,
            light_purity,
            heavy_leak,
        } => {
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
        Command::Fit {
            first,
            second,
            data,
            model,
            pressure,
            svg: drawing,
        } => {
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
                let pts = vle_points(&mix.txy(p, 51)?);
                let measured: Vec<(f64, f64)> = points.iter().map(|d| (d.x, d.y)).collect();
                let title = format!("{} fitted to {} points", f.activity.name(), points.len());
                save(
                    path,
                    &svg::xy(&pts, &measured, &mix.components[0].name, &title),
                )?;
            }
            for z in azeotrope::find(&mix, p)? {
                s += &format!(
                    "{} azeotrope at {:.4}, {:.2} C\n",
                    z.kind.describe(),
                    z.x,
                    z.t - units::ZERO_CELSIUS
                );
            }
            write_out(out, &s)?;
            Ok(0)
        }
        Command::Residue {
            what,
            pressure,
            seeds,
            svg: drawing,
        } => residue_command(&what, pressure.as_deref(), seeds, drawing.as_deref(), out),
        Command::Design { file, steps } => {
            let col = spec::load(&file)?;
            let d = design::run(&col)?;
            write_out(out, &design_text(&col, &d, steps))?;
            Ok(0)
        }
        Command::Trays {
            file,
            spacing,
            flood,
            system_factor,
            turndown,
            weir,
            hole,
            open,
            efficiency,
        } => {
            let col = spec::load(&file)?;
            let d = design::run(&col)?;
            let ts = units::length(&spacing)?;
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
                "section",
                "F_LV",
                "C_sb m/s",
                "flood m/s",
                "downcomer %",
                "diameter m",
                "at chosen"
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
            layout.weir_height = units::length(&weir)?;
            layout.hole_diameter = units::length(&hole)?;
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
                d.stages,
                d.feed_stage,
                e,
                ts,
                efficiency::Allowances::default(),
            )?;
            s += &match efficiency {
                Some(_) => format!("overall efficiency {} as given", tidy(e)),
                None => format!(
                    "O'Connell efficiency {:.2} (alpha {:.2}, viscosity {:.3} mPa s at {:.1} C)",
                    e,
                    oc.alpha,
                    oc.viscosity,
                    oc.t_mean - units::ZERO_CELSIUS
                ),
            };
            s += &format!(
                ": {} real trays, feed on tray {}, {:.1} m tangent to tangent\n",
                h.trays, h.feed_tray, h.height
            );
            for p in &problems {
                s += &format!("check: {p}\n");
            }
            write_out(out, &s)?;
            Ok(if problems.is_empty() { 0 } else { 3 })
        }
        Command::Pressure {
            file,
            coolant,
            approach,
            tray_drop,
            trays,
            max_bottom,
        } => {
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
            let c = |t: f64| t - units::ZERO_CELSIUS;
            let mut s = format!(
                "{}: distillate condenses at {:.1} C under {} kPa\n",
                col.name,
                c(basis.coolant + basis.approach),
                tidy(ch.condensing)
            );
            s += &format!(
                "{}, reflux drum {} kPa, top {} kPa, reboiler {} kPa over {} trays\n",
                ch.condenser.describe(),
                tidy(ch.reflux_drum),
                tidy(ch.top),
                tidy(ch.bottom),
                n
            );
            s += &format!("bottoms boil at {:.1} C", c(ch.t_bottom));
            s += if ch.held_down {
                ", held down to the bottoms limit\n"
            } else {
                "\n"
            };
            write_out(out, &s)?;
            Ok(0)
        }
        Command::Utilities {
            file,
            steam_price,
            water_price,
            hours,
            water_in,
        } => {
            let col = spec::load(&file)?;
            let d = design::run(&col)?;
            let prices = utilities::Prices {
                steam: steam_price,
                water: water_price,
                hours,
                water_in: units::temperature(&water_in)?,
                ..utilities::Prices::default()
            };
            let u = utilities::draw(&d.duties, prices)?;
            let mut s = format!("{}\n", col.name);
            s += &duty_lines(&d.duties);
            s += &format!("cooling water {} m3/h\n", tidy(u.water));
            if let Some(l) = u.steam_level {
                s += &format!(
                    "{} at {} kPa gauge ({:.1} C): {} kg/h\n",
                    l.name,
                    tidy(l.gauge),
                    l.temperature() - units::ZERO_CELSIUS,
                    tidy(u.steam)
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
        Command::Packing {
            file,
            packing: name,
            flood,
        } => packing_command(&file, &name, flood, out),
        Command::Cost {
            file,
            vessel_price,
            capital_charge,
            steam_price,
        } => {
            let col = spec::load(&file)?;
            let d = design::run(&col)?;
            let mut rates = cost::Rates {
                vessel: vessel_price,
                capital_charge,
                ..cost::Rates::default()
            };
            rates.prices.steam = steam_price;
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
        Command::Optimise {
            file,
            from,
            to,
            steps,
            capital_charge,
            steam_price,
        } => {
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
        Command::Report { file, output } => {
            let col = spec::load(&file)?;
            let text = report::markdown(&col)?;
            match output {
                Some(path) => {
                    save(&path, &text)?;
                    write_out(out, &format!("report written to {}\n", path.display()))?;
                }
                None => write_out(out, &text)?,
            }
            Ok(0)
        }
        Command::Check { file } => {
            let col = spec::load(&file)?;
            let findings = check::check(&col)?;
            let mut s = format!("{}: ", col.name);
            if findings.is_empty() {
                s += "nothing to look at\n";
            } else {
                s += &format!("{}\n", plural(findings.len(), "finding"));
            }
            for f in &findings {
                let tag = match f.severity {
                    check::Severity::Warning => "warning",
                    check::Severity::Note => "note",
                };
                s += &format!("{tag}: {}\n", f.message);
            }
            write_out(out, &s)?;
            let warned = findings
                .iter()
                .any(|f| f.severity == check::Severity::Warning);
            Ok(if warned { 3 } else { 0 })
        }
        Command::Info { file } => {
            let col = spec::load(&file)?;
            write_out(out, &info(&col)?)?;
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

/// Read "name=fraction" items into the components and the fractions, in the order given.
pub fn parse_mixture(items: &[String]) -> Result<(Vec<Component>, Vec<f64>)> {
    let (comps, raw) = parse_amounts(items)?;
    Ok((comps, crate::numeric::normalise(&raw)?))
}

/// Read "name=amount" items into the components and the amounts as written.
pub fn parse_amounts(items: &[String]) -> Result<(Vec<Component>, Vec<f64>)> {
    let mut names = Vec::new();
    let mut fractions = Vec::new();
    for item in items {
        let (name, value) = item.rsplit_once('=').ok_or_else(|| Error::Parse {
            what: "a component and fraction (name=fraction)",
            text: item.clone(),
        })?;
        let v: f64 = value.trim().parse().map_err(|_| Error::Parse {
            what: "a fraction",
            text: value.to_string(),
        })?;
        names.push(name.trim().to_string());
        fractions.push(v);
    }
    let refs: Vec<&str> = names.iter().map(String::as_str).collect();
    if fractions.iter().any(|v| !(v.is_finite() && *v >= 0.0)) {
        return Err(Error::range("an amount in the mixture is negative"));
    }
    Ok((component::find_all(&refs)?, fractions))
}

fn point(args: &PointArgs, bubble: bool, out: &mut dyn Write) -> Result<u8> {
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

/// The mixture of the given components, with the built in model unless told to be ideal.
fn mixture(comps: Vec<Component>, ideal: bool) -> Mixture {
    if ideal {
        Mixture::ideal(comps)
    } else {
        Mixture::with_builtin(comps)
    }
}

/// Words for a q value.
pub fn describe_q(q: f64) -> &'static str {
    const EPS: f64 = 1e-6;
    if q > 1.0 + EPS {
        "subcooled liquid"
    } else if q >= 1.0 - EPS {
        "saturated liquid"
    } else if q > EPS {
        "part vaporised"
    } else if q >= -EPS {
        "saturated vapour"
    } else {
        "superheated vapour"
    }
}

fn mccabe_command(args: &McCabeArgs, out: &mut dyn Write) -> Result<u8> {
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
        "{a} from {b} at {} kPa, {} liquid\n",
        tidy(p),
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
            "stages {:.2} with the reboiler, feed on stage {} from the top\n",
            d.stages, d.feed_stage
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
    let duty = energy::duties(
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
    s += &duty_lines(&duty);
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
    if args.steps {
        s += &format!("{:>6} {:>8} {:>8}\n", "stage", "x", "y");
        for (i, (x, y)) in d.steps.iter().enumerate() {
            s += &format!("{:>6} {:>8.4} {:>8.4}\n", i + 1, x, y);
        }
    }
    write_out(out, &s)?;
    Ok(0)
}

/// Write a file, naming it in any error.
pub(crate) fn save(path: &std::path::Path, text: &str) -> Result<()> {
    std::fs::write(path, text).map_err(|e| Error::io(path, e))
}

fn feed_q(mix: &Mixture, z: &[f64], p: f64, q: Option<f64>, t: Option<&str>) -> Result<f64> {
    match (q, t) {
        (Some(q), _) => Ok(q),
        (None, Some(t)) => thermo::q_value(
            mix,
            z,
            p,
            thermo::FeedState::Temperature(units::temperature(t)?),
        ),
        (None, None) => Ok(1.0),
    }
}

fn shortcut_command(args: &ShortcutArgs, out: &mut dyn Write) -> Result<u8> {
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
        "shortcut design, {} to {} at {} kPa, feed q {:.3}\n",
        mix.components[keys.light].name,
        mix.components[keys.heavy].name,
        tidy(p),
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
    s += &duty_lines(&duty);
    write_out(out, &s)?;
    Ok(0)
}

fn duty_lines(d: &energy::Duties) -> String {
    let c = |t: f64| t - units::ZERO_CELSIUS;
    format!(
        "condenser {} kW from {:.1} to {:.1} C, reboiler {} kW at {:.1} C\n",
        tidy(d.condenser),
        c(d.t_condenser_in),
        c(d.t_condenser_out),
        tidy(d.reboiler),
        c(d.t_reboiler)
    )
}

fn info(col: &spec::Column) -> Result<String> {
    let c = |t: f64| t - units::ZERO_CELSIUS;
    let z = col.z();
    let bubble = col.mix.bubble_t(&z, col.p)?;
    let dew = col.mix.dew_t(&z, col.p)?;
    let q = col.q()?;
    let mut s = format!(
        "{}\npressure {} kPa, {} liquid\n",
        col.name,
        tidy(col.p),
        col.mix.activity.name()
    );
    s += &format!(
        "feed {} kmol/h, q {:.3} ({}), bubble point {:.2} C, dew point {:.2} C\n",
        tidy(col.total_feed()),
        q,
        describe_q(q),
        c(bubble.t),
        c(dew.t)
    );
    s += &format!(
        "{:<15} {:>9} {:>10} {:>9}\n",
        "component", "fraction", "kmol/h", "nbp C"
    );
    for (i, comp) in col.mix.components.iter().enumerate() {
        s += &format!(
            "{:<15} {:>9.4} {:>10.3} {:>9.1}\n",
            comp.name,
            z[i],
            col.feed[i],
            c(comp.normal_boiling_point())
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

fn design_text(col: &spec::Column, d: &design::Summary, steps: bool) -> String {
    let mut s = format!("{}: {}\n", col.name, d.method.describe());
    s += &format!(
        "minimum reflux {:.3}, minimum stages {:.2}\n",
        d.reflux_min, d.nmin
    );
    s += &format!(
        "reflux {:.3} ({:.2} times the minimum), {:.2} equilibrium stages with the reboiler, feed on stage {}\n",
        d.reflux,
        d.reflux / d.reflux_min,
        d.stages,
        d.feed_stage
    );
    s += &format!(
        "{:<15} {:>11} {:>10}\n",
        "component", "distillate", "bottoms"
    );
    for (i, c) in col.mix.components.iter().enumerate() {
        s += &format!("{:<15} {:>11.3} {:>10.3}\n", c.name, d.d[i], d.b[i]);
    }
    s += &format!(
        "{:<15} {:>11.3} {:>10.3}\n",
        "total kmol/h",
        d.distillate(),
        d.bottoms()
    );
    s += &format!(
        "above the feed L {} V {}, below L {} V {} kmol/h\n",
        tidy(d.l),
        tidy(d.v),
        tidy(d.l_strip),
        tidy(d.v_strip)
    );
    s += &duty_lines(&d.duties);
    if steps && !d.steps.is_empty() {
        s += &format!("{:>6} {:>8} {:>8}\n", "stage", "x", "y");
        for (i, (x, y)) in d.steps.iter().enumerate() {
            s += &format!("{:>6} {:>8.4} {:>8.4}\n", i + 1, x, y);
        }
    }
    s
}

fn packing_command(
    file: &std::path::Path,
    name: &str,
    flood: f64,
    out: &mut dyn Write,
) -> Result<u8> {
    if name == "list" {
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
    let p = packing::find(name)?;
    let d = design::run(&col)?;
    let (top, bottom) = trays::loads(&col, &d)?;
    let a = packing::size(&top, &p, flood)?;
    let b = packing::size(&bottom, &p, flood)?;
    let chosen = trays::standard_diameter(a.diameter.max(b.diameter));
    let beds = packing::beds(&p, d.stages, d.feed_stage);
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
        "diameter {} m, HETP {:.2} m: {:.1} m above the feed in {}, {:.1} m below in {}\n",
        tidy(chosen),
        packing::hetp(&p),
        beds.rectifying,
        plural(beds.rectifying_beds, "bed"),
        beds.stripping,
        plural(beds.stripping_beds, "bed")
    );
    s += &format!(
        "packed height {:.1} m, pressure drop {:.1} kPa; {:.0} Pa/m at flood\n",
        beds.total(),
        drop / 1000.0,
        packing::flood_pressure_drop(&p)
    );
    for p in &problems {
        s += &format!("check: {p}\n");
    }
    write_out(out, &s)?;
    Ok(if problems.is_empty() { 0 } else { 3 })
}

/// "1 bed", "2 beds".
pub fn plural(n: usize, word: &str) -> String {
    if n == 1 {
        format!("1 {word}")
    } else {
        format!("{n} {word}s")
    }
}

fn rigorous_command(args: &RigorousArgs, out: &mut dyn Write) -> Result<u8> {
    let col = spec::load(&args.file)?;
    let d = design::run(&col)?;
    let distillate = match &args.distillate {
        Some(text) => units::molar_flow(text)?,
        None => d.distillate(),
    };
    let setup = rigorous::Setup {
        stages: args.stages.unwrap_or(d.whole_stages() + 1),
        feed_stage: args.feed_stage.unwrap_or(d.feed_stage + 1),
        feed: col.total_feed(),
        z: col.z(),
        q: d.q,
        distillate,
        reflux: args.reflux.unwrap_or(d.reflux),
        p_top: col.p,
        p_drop: units::pressure_difference(&args.stage_drop)?,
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
    s += &format!(
        "condenser {} kW, reboiler {} kW\n",
        tidy(p.condenser),
        tidy(p.reboiler)
    );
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
fn short(name: &str) -> String {
    name.chars().take(9).collect()
}

fn batch_command(args: &BatchArgs, out: &mut dyn Write) -> Result<u8> {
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
    write_out(out, &s)?;
    Ok(0)
}

fn residue_command(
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

fn vle_points(curve: &[crate::vle::Equilibrium]) -> Vec<svg::VlePoint> {
    curve
        .iter()
        .map(|e| (e.x[0], e.y[0], e.t - units::ZERO_CELSIUS))
        .collect()
}
