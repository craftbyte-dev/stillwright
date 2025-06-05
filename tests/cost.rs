mod common;

use common::close;
use stillwright::cost::{self, Rates};
use stillwright::design;
use stillwright::spec;

#[test]
fn a_low_pressure_tower_gets_the_minimum_plate() {
    let r = Rates::default();
    let v = cost::vessel(1.9, 23.0, 120.0, &r).unwrap();
    // 19 kPa gauge operating: designed to 189 kPa gauge, which needs only about 4.5 mm
    close(v.design_pressure, 18.675 + 170.0, 1e-9);
    assert_eq!(v.thickness, 0.008);
    let plate = std::f64::consts::PI * 1.9 * 23.0 + 2.0 * 1.09 * 1.9 * 1.9;
    close(v.mass, plate * 0.008 * 7850.0, 1e-9);
}

#[test]
fn a_high_pressure_tower_is_set_by_the_asme_formula() {
    let r = Rates::default();
    let v = cost::vessel(2.0, 30.0, 2000.0, &r).unwrap();
    let p = (2000.0 - 101.325) * 1.1;
    let want = p * 1.0 / (137_900.0 * 0.85 - 0.6 * p) + 0.003;
    close(v.thickness, want, 1e-12);
    assert!(v.thickness > 0.02 && v.thickness < 0.03, "{}", v.thickness);
}

#[test]
fn the_plate_floor_steps_with_diameter() {
    assert_eq!(cost::minimum_plate(1.0), 0.006);
    assert_eq!(cost::minimum_plate(2.0), 0.008);
    assert_eq!(cost::minimum_plate(4.0), 0.010);
    assert!(cost::vessel(0.0, 10.0, 200.0, &Rates::default()).is_err());
}

#[test]
fn the_costing_adds_up() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let r = Rates::default();
    let k = cost::cost(&col, &d, &r).unwrap();
    close(
        k.capital,
        k.shell_cost + k.tray_cost + k.exchanger_cost,
        1e-9,
    );
    close(k.capital_per_year, 0.2 * k.capital, 1e-9);
    close(
        k.total_per_year,
        k.capital_per_year + k.energy_per_year,
        1e-9,
    );
    // a few hundred square metres of exchanger for a few megawatts
    assert!(
        k.condenser_area > 50.0 && k.condenser_area < 400.0,
        "{}",
        k.condenser_area
    );
    assert!(
        k.reboiler_area > 50.0 && k.reboiler_area < 300.0,
        "{}",
        k.reboiler_area
    );
    // energy dominates for a column like this
    assert!(k.energy_per_year > k.capital_per_year);
}

#[test]
fn dearer_steel_raises_only_the_shell() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let a = cost::cost(&col, &d, &Rates::default()).unwrap();
    let b = cost::cost(
        &col,
        &d,
        &Rates {
            vessel: 24.0,
            ..Rates::default()
        },
    )
    .unwrap();
    close(b.shell_cost, 2.0 * a.shell_cost, 1e-9);
    close(b.tray_cost, a.tray_cost, 1e-12);
}

#[test]
fn the_sweep_finds_a_least_cost_reflux_between_its_ends() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    // with dear capital the optimum sits clear of the minimum reflux
    let r = Rates {
        capital_charge: 1.0,
        vessel: 60.0,
        tray: 8000.0,
        ..Rates::default()
    };
    let o = cost::optimise(&col, &r, 1.02, 1.6, 12).unwrap();
    assert_eq!(o.trials.len(), 12);
    assert!(o.best > 0 && o.best < 11, "{}", o.best);
    assert!(o.refined > 1.02 && o.refined < 1.6);
    let least = o.trials[o.best].costing.total_per_year;
    assert!(o.trials.iter().all(|t| t.costing.total_per_year >= least));
    // trays fall and utilities rise along the sweep
    assert!(o.trials[0].costing.trays > o.trials[11].costing.trays);
    assert!(o.trials[0].costing.energy_per_year < o.trials[11].costing.energy_per_year);
}

#[test]
fn cheap_capital_pushes_the_optimum_toward_the_minimum() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let o = cost::optimise(&col, &Rates::default(), 1.05, 2.0, 6).unwrap();
    assert_eq!(o.best, 0);
    assert_eq!(o.refined, 1.05);
}

#[test]
fn a_bad_sweep_is_refused() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    assert!(cost::optimise(&col, &Rates::default(), 0.9, 2.0, 5).is_err());
    assert!(cost::optimise(&col, &Rates::default(), 1.1, 2.0, 2).is_err());
}
