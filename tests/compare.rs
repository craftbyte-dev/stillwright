mod common;

use stillwright::compare;
use stillwright::design;
use stillwright::spec;

fn column(name: &str) -> spec::Column {
    spec::load(std::path::Path::new(&format!("examples/{name}.toml"))).unwrap()
}

#[test]
fn packing_loses_far_less_pressure_than_trays() {
    let col = column("benzene-toluene");
    let d = design::run(&col).unwrap();
    let (t, p) = compare::compare(&col, &d).unwrap();
    assert_eq!(t.name, "sieve trays");
    assert!(
        p.pressure_drop < 0.5 * t.pressure_drop,
        "{} {}",
        p.pressure_drop,
        t.pressure_drop
    );
    assert!(t.diameter > 0.5 && p.diameter > 0.5);
    assert!(t.shell > 1000.0 && p.shell > 1000.0);
}

#[test]
fn the_packed_height_counts_the_beds_and_their_gaps() {
    let col = column("depentaniser");
    let d = design::run(&col).unwrap();
    let (_, p) = compare::compare(&col, &d).unwrap();
    let pk = stillwright::packing::find(&col.packing.name).unwrap();
    let beds = stillwright::packing::beds(&pk, d.shell_stages(), d.shell_feed_stage());
    let gaps = (beds.rectifying_beds + beds.stripping_beds - 1) as f64;
    let want = beds.total() + gaps * compare::BED_GAP + 1.2 + 1.8;
    assert!((p.height - want).abs() < 1e-9, "{} {want}", p.height);
}
