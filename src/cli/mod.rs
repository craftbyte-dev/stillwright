//! The command line: parse the arguments, run one command, write to the given output.
//!
//! Exit codes: 0 for an answer, 2 for an error, 3 when a check found something to look at.
mod columns;
mod equilibrium;
mod sizing;
mod still;

use std::io::Write;

use clap::{Parser, Subcommand};

use crate::azeotrope;
use crate::batch;
use crate::check;
use crate::compare;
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
use crate::sweep;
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
        /// Only those whose normal boiling point lies between two temperatures, as in 60C,120C
        #[arg(long, value_delimiter = ',', conflicts_with = "name")]
        boils_between: Vec<String>,
        /// Print the table as JSON
        #[arg(long, conflicts_with = "name")]
        json: bool,
    },
    /// Bubble point of a liquid, as in: bubble benzene=0.4 toluene=0.6 --pressure 1atm
    Bubble(PointArgs),
    /// Dew point of a vapour, given the same way as a bubble point
    Dew(PointArgs),
    /// The T-x-y table of a binary at one pressure
    Vle(VleArgs),
    /// Azeotropes of a binary, at one or more pressures
    Azeotrope(AzeotropeArgs),
    /// Flash a feed at a temperature, or to a vapour fraction, at one pressure
    Flash(FlashArgs),
    /// The bubble and dew points and q value of a feed at the column pressure
    Feed(FeedArgs),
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
    Trays(TraysArgs),
    /// Choose the operating pressure for the column in a description file
    Pressure(PressureArgs),
    /// Cooling water, steam and their yearly cost for the column in a description file
    Utilities(UtilitiesArgs),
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
    /// Boil off part of a multicomponent charge in a simple still, as in:
    /// rayleigh pentane=30 hexane=40 heptane=30 --share 0.4
    Rayleigh {
        /// Components and their amounts in kmol, as name=amount
        #[arg(required = true)]
        charge: Vec<String>,
        /// Share of the charge boiled off
        #[arg(long)]
        share: f64,
        /// Pressure
        #[arg(long, short, default_value = "1 atm")]
        pressure: String,
    },
    /// Pressure swing distillation across a pressure sensitive azeotrope
    Swing(SwingArgs),
    /// Fit activity coefficient constants of a binary to measured data
    Fit(FitArgs),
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
    Cost(CostArgs),
    /// Heat a cold feed with the hot bottoms and see what the reboiler saves
    Preheat(PreheatArgs),
    /// Compress the overhead to boil the bottoms: power against steam
    Heatpump(HeatpumpArgs),
    /// Find the reflux that costs least per year, capital and utilities together
    Optimise(OptimiseArgs),
    /// Sketch the column's elevation as SVG
    Draw {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Where to write the drawing
        #[arg(long, short)]
        output: std::path::PathBuf,
        /// Draw the packed design instead of the trayed one
        #[arg(long)]
        packed: bool,
    },
    /// Stages and reboiler duty against reflux
    Sweep {
        /// The column description, a TOML file
        file: std::path::PathBuf,
        /// Smallest multiple of the minimum reflux
        #[arg(long, default_value_t = 1.05)]
        from: f64,
        /// Largest multiple of the minimum reflux
        #[arg(long, default_value_t = 3.0)]
        to: f64,
        /// How many refluxes
        #[arg(long, default_value_t = 12)]
        steps: usize,
        /// Draw the curves into this SVG file
        #[arg(long)]
        svg: Option<std::path::PathBuf>,
    },
    /// Trays against packing for the column in a description file
    Compare {
        /// The column description, a TOML file
        file: std::path::PathBuf,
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
    Control(ControlArgs),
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
    /// Draw the run into this SVG file
    #[arg(long)]
    svg: Option<std::path::PathBuf>,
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

#[derive(clap::Args, Debug, Clone)]
struct VleArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct AzeotropeArgs {
    first: String,
    second: String,
    /// Pressures to look at, separated by commas
    #[arg(long, short, default_value = "1 atm", value_delimiter = ',')]
    pressure: Vec<String>,
}

#[derive(clap::Args, Debug, Clone)]
struct FlashArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct FeedArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct FitArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct SwingArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct TraysArgs {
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
    /// Draw the bottom tray's operating envelope into this SVG file
    #[arg(long)]
    svg: Option<std::path::PathBuf>,
}

#[derive(clap::Args, Debug, Clone)]
struct PressureArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct UtilitiesArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct CostArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct OptimiseArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct HeatpumpArgs {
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
}

#[derive(clap::Args, Debug, Clone)]
struct PreheatArgs {
    /// The column description, a TOML file, with a feed temperature
    file: std::path::PathBuf,
    /// Smallest temperature difference in the exchanger, kelvin
    #[arg(long, default_value_t = 10.0)]
    approach: f64,
    /// Overall heat transfer coefficient, kW/(m2 K)
    #[arg(long, default_value_t = 0.5)]
    u: f64,
}

#[derive(clap::Args, Debug, Clone)]
struct ControlArgs {
    /// The column description, a TOML file
    file: std::path::PathBuf,
    /// Share of the feed the distillate is nudged by
    #[arg(long, default_value_t = 0.005)]
    nudge: f64,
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
        Command::Bubble(args) => equilibrium::point(&args, true, sys, out),
        Command::Dew(args) => equilibrium::point(&args, false, sys, out),
        Command::Vle(args) => equilibrium::vle_command(&args, sys, out),
        Command::Azeotrope(args) => equilibrium::azeotrope_command(&args, sys, out),
        Command::Flash(args) => equilibrium::flash_command(&args, sys, out),
        Command::Feed(args) => equilibrium::feed_command(&args, sys, out),
        Command::Mccabe(args) => columns::mccabe_command(&args, sys, out),
        Command::Shortcut(args) => columns::shortcut_command(&args, sys, out),
        Command::Rigorous(args) => columns::rigorous_command(&args, out),
        Command::Batch(args) => still::batch_command(&args, out),
        Command::Rayleigh {
            charge,
            share,
            pressure,
        } => {
            let (comps, amounts) = parse_amounts(&charge)?;
            let mix = Mixture::with_builtin(comps);
            let r = batch::rayleigh_multi(&mix, &amounts, share, units::pressure(&pressure)?)?;
            let d_total: f64 = r.distillate.iter().sum();
            let w_total: f64 = r.still.iter().sum();
            let mut s = format!(
                "simple still boiling off {}% of {} kmol\n{:<15} {:>7} {:>10} {:>10} {:>9}\n",
                tidy(share * 100.0),
                tidy(amounts.iter().sum()),
                "component",
                "alpha",
                "overhead",
                "left",
                "recovered"
            );
            for (i, c) in mix.components.iter().enumerate() {
                s += &format!(
                    "{:<15} {:>7.3} {:>10.4} {:>10.4} {:>8.1}%\n",
                    c.name,
                    r.alpha[i],
                    r.distillate[i] / d_total,
                    r.still[i] / w_total,
                    100.0 * r.distillate[i] / amounts[i].max(1e-300)
                );
            }
            write_out(out, &s)?;
            Ok(0)
        }
        Command::Swing(args) => equilibrium::swing_command(&args, sys, out),
        Command::Fit(args) => equilibrium::fit_command(&args, sys, out),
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
        Command::Trays(args) => sizing::trays_command(&args, sys, out),
        Command::Pressure(args) => sizing::pressure_command(&args, sys, out),
        Command::Utilities(args) => sizing::utilities_command(&args, sys, out),
        Command::Packing {
            file,
            packing: name,
            flood,
        } => columns::packing_command(&file, name.as_deref(), flood, sys, out),
        Command::Cost(args) => sizing::cost_command(&args, sys, out),
        Command::Optimise(args) => sizing::optimise_command(&args, sys, out),
        Command::Heatpump(args) => sizing::heatpump_command(&args, sys, out),
        Command::Preheat(args) => sizing::preheat_command(&args, sys, out),
        Command::Draw {
            file,
            output,
            packed,
        } => {
            let col = spec::load(&file)?;
            let sketch = sizing::sketch(&col, packed)?;
            save(&output, &svg::column(&sketch))?;
            write_out(
                out,
                &format!("{} drawn to {}\n", col.name, output.display()),
            )?;
            Ok(0)
        }
        Command::Sweep {
            file,
            from,
            to,
            steps,
            svg: drawing,
        } => {
            let col = spec::load(&file)?;
            let points = sweep::run(&col, from, to, steps)?;
            let mut text = format!(
                "{}: stages against reflux\n{:>7} {:>8} {:>8} {:>6} {:>14}\n",
                col.name, "R/Rmin", "R", "stages", "feed", "reboiler"
            );
            for p in &points {
                text += &format!(
                    "{:>7.3} {:>8.3} {:>8.2} {:>6} {:>14}\n",
                    p.times_minimum,
                    p.reflux,
                    p.stages,
                    p.feed_stage,
                    sys.duty(p.reboiler)
                );
            }
            if let Some(k) = sweep::knee(&points) {
                text += &format!(
                    "past {k:.2} times the minimum another tenth of reflux saves less than a stage\n"
                );
            }
            if let Some(path) = &drawing {
                save(path, &svg::sweep(&points, &col.name))?;
                text += &format!("curves written to {}\n", path.display());
            }
            write_out(out, &text)?;
            Ok(0)
        }
        Command::Compare { file } => {
            let col = spec::load(&file)?;
            let d = design::run(&col)?;
            let (t, p) = compare::compare(&col, &d)?;
            let mut s = format!(
                "{}\n{:<36} {:>10} {:>10} {:>14} {:>9}\n",
                col.name, "fitted with", "diameter", "height", "pressure drop", "shell t"
            );
            for o in [&t, &p] {
                s += &format!(
                    "{:<36} {:>10} {:>10} {:>14} {:>9.1}\n",
                    o.name,
                    sys.length(o.diameter),
                    sys.length(o.height),
                    sys.pressure_drop(o.pressure_drop),
                    o.shell / 1000.0
                );
            }
            let saved = t.pressure_drop - p.pressure_drop;
            s += &format!(
                "packing loses {} less pressure; the trayed shell is {:.0}% of the packed one\n",
                sys.pressure_drop(saved.max(0.0)),
                100.0 * t.shell / p.shell
            );
            if col.p < 50.0 && saved > 0.0 {
                s += "under vacuum every kilopascal saved lowers the bottoms temperature: packing is the usual choice\n";
            }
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
        Command::Control(args) => sizing::control_command(&args, sys, out),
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
        Command::Components {
            name,
            boils_between,
            json,
        } => {
            if let Some(n) = name {
                write_out(out, &equilibrium::component_card(&component::find(&n)?))?;
                return Ok(0);
            }
            let range = match boils_between.as_slice() {
                [] => None,
                [lo, hi] => Some((units::temperature(lo)?, units::temperature(hi)?)),
                _ => {
                    return Err(Error::spec(
                        "give two temperatures to boil between, as in --boils-between 60C,120C",
                    ))
                }
            };
            let chosen = component::boiling_between(range);
            let text = if json {
                let rows: Vec<serde_json::Value> = chosen
                    .iter()
                    .map(|c| {
                        serde_json::json!({
                            "name": c.name,
                            "formula": c.formula,
                            "molar_mass": c.molar_mass,
                            "normal_boiling_point_k": c.normal_boiling_point(),
                            "tc_k": c.tc,
                            "pc_kpa": c.pc,
                            "omega": c.omega,
                        })
                    })
                    .collect();
                to_json(&rows)?
            } else {
                equilibrium::component_table(&chosen)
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
