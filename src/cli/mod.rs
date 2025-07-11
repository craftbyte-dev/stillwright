//! The command line: parse the arguments, run one command, write to the given output.
//!
//! Exit codes: 0 for an answer, 2 for an error, 3 when a check found something to look at.
mod columns;
mod equilibrium;
mod still;

use std::io::Write;

use clap::{Parser, Subcommand};

use crate::azeotrope;
use crate::batch;
use crate::check;
use crate::component::{self, Component};
use crate::control;
use crate::cost;
use crate::design;
use crate::efficiency;
use crate::energy;
use crate::error::{Error, Result};
use crate::fit;
use crate::flash;
use crate::heatpump;
use crate::mccabe;
use crate::packing;
use crate::preheat;
use crate::pressure;
use crate::report;
use crate::residue;
use crate::rigorous;
use crate::sequence;
use crate::shortcut;
use crate::spec;
pub use crate::spec::{parse_reflux, Reflux};
use crate::svg;
use crate::swing;
use crate::template;
use crate::thermo;
use crate::topics;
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
    /// Report in Fahrenheit, psia, lbmol/h, MMBtu/h and feet
    #[arg(long, global = true)]
    us: bool,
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
    /// Write a first column description for a feed, as in: new benzene=0.4 toluene=0.6
    New {
        /// Components and fractions, as name=fraction
        #[arg(required = true)]
        feed: Vec<String>,
        /// Feed flow in kmol/h
        #[arg(long, default_value_t = 100.0)]
        flow: f64,
        /// The light and heavy keys, separated by a comma; picked from the feed if left out
        #[arg(long, value_delimiter = ',')]
        keys: Vec<String>,
    },
    /// Explain the method behind a command; with no topic, list the topics
    Explain {
        /// The topic, or the start of its name
        topic: Option<String>,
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
        /// Print the design as JSON
        #[arg(long, conflicts_with = "steps")]
        json: bool,
    },
    /// Size sieve trays for the column in a description file
    Trays {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Tray spacing [file or 600 mm]
        #[arg(long)]
        spacing: Option<String>,
        /// Fraction of flood to design to [file or 0.8]
        #[arg(long)]
        flood: Option<f64>,
        /// System factor for foaming, 1 for a non foaming system [file or 1]
        #[arg(long)]
        system_factor: Option<f64>,
        /// Share of the design loads the trays must still handle without weeping [file or 0.7]
        #[arg(long)]
        turndown: Option<f64>,
        /// Outlet weir height [file or 50 mm]
        #[arg(long)]
        weir: Option<String>,
        /// Hole diameter [file or 5 mm]
        #[arg(long)]
        hole: Option<String>,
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
        /// Price of a tonne of steam [file or 25]
        #[arg(long)]
        steam_price: Option<f64>,
        /// Price of a cubic metre of cooling water [file or 0.05]
        #[arg(long)]
        water_price: Option<f64>,
        /// Hours run in a year [file or 8000]
        #[arg(long)]
        hours: Option<f64>,
        /// Cooling water supply temperature [file or 30 C]
        #[arg(long)]
        water_in: Option<String>,
    },
    /// Size a packed column for the column in a description file
    Packing {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// The packing, by a fragment of its catalogue name; "list" prints the catalogue
        /// [file or pall 38]
        #[arg(long)]
        packing: Option<String>,
        /// Fraction of flood to design to [file or 0.7]
        #[arg(long)]
        flood: Option<f64>,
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
        /// Price of a tonne of steam [file or 25]
        #[arg(long)]
        steam_price: Option<f64>,
    },
    /// Heat a cold feed with the hot bottoms and see what the reboiler saves
    Preheat {
        /// The column description, a TOML file, with a feed temperature
        file: std::path::PathBuf,
        /// Smallest temperature difference in the exchanger, kelvin
        #[arg(long, default_value_t = 10.0)]
        approach: f64,
        /// Overall heat transfer coefficient, kW/(m2 K)
        #[arg(long, default_value_t = 0.5)]
        u: f64,
    },
    /// Compress the overhead to boil the bottoms: power against steam
    Heatpump {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Temperature approach in the combined reboiler and condenser, kelvin
        #[arg(long, default_value_t = 8.0)]
        approach: f64,
        /// Isentropic efficiency of the compressor
        #[arg(long, default_value_t = 0.75)]
        efficiency: f64,
        /// Price of a kilowatt hour
        #[arg(long, default_value_t = 0.10)]
        power_price: f64,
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
    /// Pick a tray to control the temperature on, by slope and by sensitivity
    Control {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Share of the feed the distillate is nudged by
        #[arg(long, default_value_t = 0.005)]
        nudge: f64,
    },
    /// Rank the sequences of sharp splits that take a feed apart, as in:
    /// sequence pentane=20 hexane=30 heptane=30 octane=20
    Sequence {
        /// Components and their feed flows in kmol/h, as name=flow
        #[arg(required = true)]
        feed: Vec<String>,
        /// How many sequences to print, cheapest first
        #[arg(long, default_value_t = 5)]
        top: usize,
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
    /// Print the profile as JSON
    #[arg(long)]
    json: bool,
    /// Write the stage table to this CSV file
    #[arg(long)]
    csv: Option<std::path::PathBuf>,
    /// Murphree vapour efficiency of the trays
    #[arg(long, default_value_t = 1.0)]
    murphree: f64,
    /// Rate every tray against the tower the design sizes
    #[arg(long)]
    rate: bool,
    /// Draw a saturated liquid side stream from this stage
    #[arg(long, requires = "side_flow")]
    side_stage: Option<usize>,
    /// Flow of the side stream
    #[arg(long, requires = "side_stage")]
    side_flow: Option<String>,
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
    /// Condense only the reflux: the distillate leaves as vapour
    #[arg(long)]
    partial: bool,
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
    /// Write the stages to this CSV file
    #[arg(long)]
    csv: Option<std::path::PathBuf>,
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
    let sys = if cli.us {
        units::System::Us
    } else {
        units::System::Si
    };
    match cli.command {
        Command::Convert { quantity, unit } => {
            let value = units::convert(&quantity, &unit)?;
            write_out(out, &format!("{} {}\n", tidy(value), unit))?;
            Ok(0)
        }
        Command::Bubble(args) => equilibrium::point(&args, true, out),
        Command::Dew(args) => equilibrium::point(&args, false, out),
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
        Command::Mccabe(args) => columns::mccabe_command(&args, sys, out),
        Command::Shortcut(args) => columns::shortcut_command(&args, sys, out),
        Command::Rigorous(args) => columns::rigorous_command(&args, out),
        Command::Batch(args) => still::batch_command(&args, out),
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
        } => {
            equilibrium::residue_command(&what, pressure.as_deref(), seeds, drawing.as_deref(), out)
        }
        Command::Design { file, steps, json } => {
            let col = spec::load(&file)?;
            let d = design::run(&col)?;
            let text = if json {
                to_json(&Labelled {
                    name: &col.name,
                    components: col.mix.components.iter().map(|c| c.name.as_str()).collect(),
                    result: &d,
                })?
            } else {
                columns::design_text(&col, &d, steps, sys)
            };
            write_out(out, &text)?;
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
        Command::Packing {
            file,
            packing: name,
            flood,
        } => columns::packing_command(&file, name.as_deref(), flood, out),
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
        Command::Heatpump {
            file,
            approach,
            efficiency,
            power_price,
            steam_price,
        } => {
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
        Command::Preheat { file, approach, u } => {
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
        Command::Control { file, nudge } => {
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
        Command::Sequence { feed, top } => {
            let (comps, flows) = parse_amounts(&feed)?;
            let ranked = sequence::rank(&comps, &flows)?;
            let name = |i: &usize| comps[*i].name.as_str();
            let mut s = format!(
                "{} ways to separate {}; vapour at {}x the minimum reflux\n",
                ranked.len(),
                plural(comps.len(), "component"),
                1.3
            );
            for (n, seq) in ranked.iter().take(top).enumerate() {
                s += &format!(
                    "{}. {} kmol/h of vapour in all\n",
                    n + 1,
                    tidy(seq.vapour.round())
                );
                for c in &seq.cuts {
                    let a: Vec<&str> = c.overhead.iter().map(name).collect();
                    let b: Vec<&str> = c.bottoms.iter().map(name).collect();
                    s += &format!(
                        "   {} | {} at {} kPa: {} kmol/h\n",
                        a.join(" "),
                        b.join(" "),
                        tidy((c.pressure * 10.0).round() / 10.0),
                        tidy(c.vapour.round())
                    );
                }
            }
            write_out(out, &s)?;
            Ok(0)
        }
        Command::Info { file } => {
            let col = spec::load(&file)?;
            write_out(out, &columns::info(&col, sys)?)?;
            Ok(0)
        }
        Command::New { feed, flow, keys } => {
            let (comps, z) = parse_mixture(&feed)?;
            let names: Vec<String> = comps.iter().map(|c| c.name.clone()).collect();
            let keys = match keys.as_slice() {
                [] => None,
                [l, h] => Some((l.as_str(), h.as_str())),
                _ => return Err(Error::spec("give two keys, as in --keys benzene,toluene")),
            };
            let d = template::draft(&names, &z, flow, keys)?;
            write_out(out, &d.toml())?;
            Ok(0)
        }
        Command::Explain { topic } => {
            let text = match topic {
                None => {
                    let mut s = String::from("topics:\n");
                    for t in topics::TOPICS {
                        s += &format!("  {:<12} {}\n", t.name, t.summary);
                    }
                    s
                }
                Some(name) => {
                    let t = topics::find(&name).ok_or_else(|| {
                        Error::spec(format!(
                            "no topic called {name:?}; run explain alone for the list"
                        ))
                    })?;
                    format!("{}: {}\n\n{}", t.name, t.summary, topics::wrap(t.text, 88))
                }
            };
            write_out(out, &text)?;
            Ok(0)
        }
        Command::Components { name } => {
            let text = match name {
                Some(n) => equilibrium::component_card(&component::find(&n)?),
                None => equilibrium::component_table(&component::library()),
            };
            write_out(out, &text)?;
            Ok(0)
        }
    }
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

fn duty_lines(d: &energy::Duties, sys: units::System) -> String {
    format!(
        "condenser {} from {} to {}, reboiler {} at {}\n",
        sys.duty(d.condenser),
        sys.temperature(d.t_condenser_in, 1),
        sys.temperature(d.t_condenser_out, 1),
        sys.duty(d.reboiler),
        sys.temperature(d.t_reboiler, 1)
    )
}

/// "1 bed", "2 beds".
pub fn plural(n: usize, word: &str) -> String {
    if n == 1 {
        format!("1 {word}")
    } else {
        format!("{n} {word}s")
    }
}

/// A result with the column name and component order beside it, for JSON output.
#[derive(serde::Serialize)]
pub(crate) struct Labelled<'a, T: serde::Serialize> {
    pub name: &'a str,
    pub components: Vec<&'a str>,
    pub result: &'a T,
}

/// Pretty JSON with a closing newline.
pub(crate) fn to_json<T: serde::Serialize>(value: &T) -> Result<String> {
    serde_json::to_string_pretty(value)
        .map(|s| s + "\n")
        .map_err(|e| Error::range(format!("could not write JSON: {e}")))
}
