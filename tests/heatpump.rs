mod common;

use common::close;
use stillwright::design;
use stillwright::heatpump;
use stillwright::spec;
use stillwright::utilities::Prices;

const SPLITTER: &str = r#"
name = "close boiling splitter"
pressure = "1.2 bar"

[feed]
flow = "200 kmol/h"
components = ["ethylbenzene", "p-xylene"]
fractions = [0.5, 0.5]

[column]
light_key = "ethylbenzene"
heavy_key = "p-xylene"
light_recovery = 0.9
reflux = "1.2x"
"#;

#[test]
fn a_close_boiling_split_recompresses_cheaply() {
    let col = spec::parse(SPLITTER).unwrap();
    let d = design::run(&col).unwrap();
    let h = heatpump::evaluate(&col, &d, 8.0, 0.75, 0.10, Prices::default()).unwrap();
    // a lift of only a few kelvin: a small ratio and a high coefficient of performance
    assert!(h.pressure_ratio() < 1.8, "{}", h.pressure_ratio());
    assert!(h.cop > 8.0, "{}", h.cop);
    assert!(h.saving() > 0.0);
    // the compressed vapour really does condense where it must
    let xd: Vec<f64> = d.d.iter().map(|v| v / d.distillate()).collect();
    close(
        col.mix.dew_t(&xd, h.discharge).unwrap().t,
        h.condense_at,
        1e-6,
    );
    assert!(h.t_discharge > d.duties.t_condenser_in);
}

#[test]
fn a_wide_lift_costs_more_power_than_the_steam_it_saves() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let h = heatpump::evaluate(&col, &d, 8.0, 0.75, 0.10, Prices::default()).unwrap();
    assert!(h.pressure_ratio() > 2.0, "{}", h.pressure_ratio());
    let close_col = spec::parse(SPLITTER).unwrap();
    let cd = design::run(&close_col).unwrap();
    let ch = heatpump::evaluate(&close_col, &cd, 8.0, 0.75, 0.10, Prices::default()).unwrap();
    assert!(h.cop < ch.cop);
}

#[test]
fn a_better_compressor_draws_less_power() {
    let col = spec::parse(SPLITTER).unwrap();
    let d = design::run(&col).unwrap();
    let a = heatpump::evaluate(&col, &d, 8.0, 0.6, 0.10, Prices::default()).unwrap();
    let b = heatpump::evaluate(&col, &d, 8.0, 0.9, 0.10, Prices::default()).unwrap();
    close(a.power * 0.6, b.power * 0.9, 1e-9);
    assert!(heatpump::evaluate(&col, &d, 8.0, 0.0, 0.10, Prices::default()).is_err());
    assert!(heatpump::evaluate(&col, &d, -1.0, 0.7, 0.10, Prices::default()).is_err());
}
