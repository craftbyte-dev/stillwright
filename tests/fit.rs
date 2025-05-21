mod common;

use common::close;
use stillwright::activity::Activity;
use stillwright::component;
use stillwright::fit::{self, Model, Point};
use stillwright::numeric::nelder_mead;
use stillwright::vle::Mixture;

fn ethanol_water() -> Vec<Point> {
    let text = std::fs::read_to_string("examples/ethanol-water-1atm.csv").unwrap();
    fit::parse_csv(&text).unwrap()
}

#[test]
fn nelder_mead_finds_the_bottom_of_a_bowl_and_rosenbrocks_valley() {
    let (x, f) = nelder_mead(
        |p| (p[0] - 3.0).powi(2) + (p[1] + 1.0).powi(2),
        &[0.0, 0.0],
        1.0,
        1e-14,
        2000,
    );
    close(x[0], 3.0, 1e-5);
    close(x[1], -1.0, 1e-5);
    assert!(f < 1e-9);
    let rosen = |p: &[f64]| (1.0 - p[0]).powi(2) + 100.0 * (p[1] - p[0] * p[0]).powi(2);
    let (x, _) = nelder_mead(rosen, &[-1.2, 1.0], 0.5, 1e-16, 10000);
    close(x[0], 1.0, 1e-3);
}

#[test]
fn the_example_data_reads() {
    let d = ethanol_water();
    assert_eq!(d.len(), 15);
    close(d[0].t.unwrap(), 95.5 + 273.15, 1e-9);
}

#[test]
fn van_laar_fitted_to_carey_and_lewis_lands_near_the_handbook_constants() {
    let comps = component::find_all(&["ethanol", "water"]).unwrap();
    let f = fit::fit(&comps, &ethanol_water(), 101.325, Model::VanLaar).unwrap();
    let Activity::VanLaar { a12, a21 } = f.activity else {
        panic!("expected van Laar")
    };
    assert!((a12 - 1.68).abs() < 0.3, "{a12}");
    assert!((a21 - 0.92).abs() < 0.2, "{a21}");
    assert!(f.rms_y < 0.015, "{}", f.rms_y);
    assert!(f.rms_t.unwrap() < 1.0, "{:?}", f.rms_t);
}

#[test]
fn a_fit_recovers_constants_it_made_the_data_from() {
    let comps = component::find_all(&["acetone", "methanol"]).unwrap();
    let truth = Mixture::new(comps.clone(), Activity::Margules { a12: 0.6, a21: 0.4 }).unwrap();
    let data: Vec<Point> = (1..10)
        .map(|i| {
            let x = i as f64 / 10.0;
            let e = truth.bubble_t(&[x, 1.0 - x], 101.325).unwrap();
            Point {
                x,
                y: e.y[0],
                t: Some(e.t),
            }
        })
        .collect();
    let f = fit::fit(&comps, &data, 101.325, Model::Margules).unwrap();
    let Activity::Margules { a12, a21 } = f.activity else {
        panic!("expected Margules")
    };
    close(a12, 0.6, 1e-3);
    close(a21, 0.4, 1e-3);
    assert!(f.rms_y < 1e-5);
}

#[test]
fn wilson_also_fits_the_ethanol_data() {
    let comps = component::find_all(&["ethanol", "water"]).unwrap();
    let f = fit::fit(&comps, &ethanol_water(), 101.325, Model::Wilson).unwrap();
    assert_eq!(f.activity.name(), "Wilson");
    assert!(f.rms_y < 0.02, "{}", f.rms_y);
}

#[test]
fn bad_data_files_are_refused() {
    assert!(fit::parse_csv("").is_err());
    assert!(fit::parse_csv("a,b\n1,2\n").is_err());
    assert!(fit::parse_csv("x,y\n0.1,0.2\n0.2,0.3\n")
        .unwrap_err()
        .to_string()
        .contains("three"));
    assert!(fit::parse_csv("x,y\n0.1,0.2\n0.2,oops\n0.3,0.4\n").is_err());
    assert!(fit::parse_csv("x,y\n0.1,0.2\n1.2,0.3\n0.3,0.4\n").is_err());
    let d = fit::parse_csv("# a comment\nY,X\n0.2,0.1\n0.3,0.2\n0.4,0.3\n").unwrap();
    assert_eq!(
        d[0],
        Point {
            x: 0.1,
            y: 0.2,
            t: None
        }
    );
    let comps = component::find_all(&["ethanol", "water", "methanol"]).unwrap();
    assert!(fit::fit(&comps, &d, 101.325, Model::VanLaar).is_err());
}
