//! stillwright: design calculations for distillation columns.
//!
//! The library holds the calculations and the command line in `cli` is a thin layer over it.
//! Internal units: kelvin, kPa absolute, kmol/h, metres and kW (see `units`).

pub mod activity;
pub mod azeotrope;
pub mod batch;
pub mod check;
pub mod cli;
pub mod compare;
pub mod component;
pub mod control;
pub mod cost;
pub mod design;
pub mod efficiency;
pub mod energy;
pub mod error;
pub mod fit;
pub mod flash;
pub mod heatpump;
pub mod mccabe;
pub mod numeric;
pub mod packing;
pub mod preheat;
pub mod pressure;
pub mod props;
pub mod report;
pub mod residue;
pub mod rigorous;
pub mod sequence;
pub mod shortcut;
pub mod spec;
pub mod svg;
pub mod sweep;
pub mod swing;
pub mod table;
pub mod template;
pub mod thermo;
pub mod topics;
pub mod trays;
pub mod units;
pub mod utilities;
pub mod vle;

pub use error::{Error, Result};
