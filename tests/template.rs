mod common;

use common::run;
use stillwright::spec;
use stillwright::template::{self, pick_keys};

fn names(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

#[test]
fn the_keys_split_the_feed_most_evenly() {
    // boiling order is as given; 0.3 + 0.25 above the cut is closest to half
    assert_eq!(
        pick_keys(&[300.0, 320.0, 340.0, 360.0], &[0.3, 0.25, 0.25, 0.2]),
        (1, 2)
    );
    // the order of the list does not matter, only the boiling points
    assert_eq!(
        pick_keys(&[360.0, 300.0, 340.0, 320.0], &[0.2, 0.3, 0.25, 0.25]),
        (3, 2)
    );
    assert_eq!(pick_keys(&[300.0, 350.0], &[0.9, 0.1]), (0, 1));
}

#[test]
fn a_draft_reads_back_as_a_column() {
    let d = template::draft(
        &names(&["n-pentane", "n-hexane", "n-heptane"]),
        &[0.3, 0.3, 0.4],
        250.0,
        None,
    )
    .unwrap();
    let col = spec::parse(&d.toml()).unwrap();
    assert_eq!(col.mix.len(), 3);
    assert!((col.total_feed() - 250.0).abs() < 1e-9);
    assert_eq!(col.mix.components[col.keys.light].name, d.light_key);
    assert_eq!(d.light_key, "n-hexane");
    assert_eq!(d.heavy_key, "n-heptane");
}

#[test]
fn a_light_overhead_raises_the_pressure_and_a_heavy_one_stays_atmospheric() {
    let light =
        template::draft(&names(&["n-butane", "n-pentane"]), &[0.5, 0.5], 100.0, None).unwrap();
    assert!(light.pressure > 300.0, "{}", light.pressure);
    assert_eq!(light.pressure % 10.0, 0.0);
    let heavy =
        template::draft(&names(&["toluene", "p-xylene"]), &[0.5, 0.5], 100.0, None).unwrap();
    assert_eq!(heavy.pressure, 110.0);
}

#[test]
fn given_keys_are_used_and_strangers_refused() {
    let d = template::draft(
        &names(&["benzene", "toluene", "p-xylene"]),
        &[0.2, 0.3, 0.5],
        100.0,
        Some(("toluene", "p-xylene")),
    )
    .unwrap();
    assert_eq!(d.light_key, "toluene");
    assert!(template::draft(
        &names(&["benzene", "toluene"]),
        &[0.5, 0.5],
        100.0,
        Some(("water", "toluene"))
    )
    .is_err());
    assert!(template::draft(&names(&["benzene"]), &[1.0], 100.0, None).is_err());
    assert!(template::draft(&names(&["benzene", "toluene"]), &[1.0], 100.0, None).is_err());
}

#[test]
fn new_prints_a_file_that_design_accepts() {
    let (code, text) = run(&["new", "benzene=0.4", "toluene=0.6", "--flow", "200"]);
    assert_eq!(code, 0, "{text}");
    let col = spec::parse(&text).unwrap();
    assert!(stillwright::design::run(&col).is_ok());
    let (code, text) = run(&["new", "benzene=0.4", "toluene=0.6", "--keys", "benzene"]);
    assert_eq!(code, 2);
    assert!(text.contains("give two keys"), "{text}");
}
