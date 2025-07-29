mod common;

use common::close;
use stillwright::activity::Activity;
use stillwright::spec::{self, parse_reflux, Reflux};
use stillwright::thermo::FeedState;

const BASE: &str = r#"
name = "test column"
pressure = "1 atm"

[feed]
flow = "100 kmol/h"
components = ["benzene", "toluene"]
fractions = [0.4, 0.6]

[column]
light_key = "benzene"
heavy_key = "toluene"
light_recovery = 0.98
"#;

#[test]
fn a_minimal_description_reads_with_defaults() {
    let c = spec::parse(BASE).unwrap();
    assert_eq!(c.name, "test column");
    close(c.p, 101.325, 1e-12);
    assert_eq!(c.feed, vec![40.0, 60.0]);
    assert_eq!(c.feed_state, FeedState::Q(1.0));
    assert_eq!(c.keys.heavy_recovery, 0.98);
    assert_eq!(c.reflux, Reflux::TimesMinimum(1.3));
    assert_eq!(c.murphree, 1.0);
    assert_eq!(c.mix.activity, Activity::Ideal);
    close(c.q().unwrap(), 1.0, 1e-12);
}

#[test]
fn the_feed_state_reads_three_ways_but_only_one_at_a_time() {
    let t = BASE.replace(
        "fractions = [0.4, 0.6]",
        "fractions = [0.4, 0.6]\ntemperature = \"40 C\"",
    );
    let c = spec::parse(&t).unwrap();
    assert_eq!(c.feed_state, FeedState::Temperature(313.15));
    assert!(c.q().unwrap() > 1.0);
    let v = BASE.replace(
        "fractions = [0.4, 0.6]",
        "fractions = [0.4, 0.6]\nvapour_fraction = 0.25",
    );
    assert_eq!(spec::parse(&v).unwrap().q().unwrap(), 0.75);
    let both = BASE.replace(
        "fractions = [0.4, 0.6]",
        "fractions = [0.4, 0.6]\nq = 1\nvapour_fraction = 0.2",
    );
    let e = spec::parse(&both).unwrap_err();
    assert!(e.to_string().contains("not several"), "{e}");
}

#[test]
fn a_known_pair_takes_its_builtin_model_unless_told_otherwise() {
    let t = BASE
        .replace("\"benzene\", \"toluene\"", "\"ethanol\", \"water\"")
        .replace("light_key = \"benzene\"", "light_key = \"ethanol\"")
        .replace("heavy_key = \"toluene\"", "heavy_key = \"water\"");
    assert_eq!(spec::parse(&t).unwrap().mix.activity.name(), "van Laar");
    let ideal = format!("{t}\n[model]\nkind = \"ideal\"\n");
    assert_eq!(spec::parse(&ideal).unwrap().mix.activity, Activity::Ideal);
}

#[test]
fn models_read_their_constants() {
    let m = format!("{BASE}\n[model]\nkind = \"Van-Laar\"\na12 = 0.2\na21 = 0.3\n");
    assert_eq!(
        spec::parse(&m).unwrap().mix.activity,
        Activity::VanLaar { a12: 0.2, a21: 0.3 }
    );
    let n = format!("{BASE}\n[model]\nkind = \"NRTL\"\nb = [[0, 10], [20, 0]]\n");
    match spec::parse(&n).unwrap().mix.activity {
        Activity::Nrtl { alpha, .. } => assert_eq!(alpha, vec![vec![0.0, 0.3], vec![0.3, 0.0]]),
        other => panic!("{other:?}"),
    }
    let w = format!("{BASE}\n[model]\nkind = \"wilson\"\na = [[0, 10], [20, 0]]\n");
    assert_eq!(spec::parse(&w).unwrap().mix.activity.name(), "Wilson");
    let missing = format!("{BASE}\n[model]\nkind = \"margules\"\na12 = 0.2\n");
    let e = spec::parse(&missing).unwrap_err();
    assert!(e.to_string().contains("needs a21"), "{e}");
    let odd = format!("{BASE}\n[model]\nkind = \"uniquac\"\n");
    assert!(spec::parse(&odd)
        .unwrap_err()
        .to_string()
        .contains("unknown model"));
}

#[test]
fn mistakes_in_the_file_are_named() {
    let typo = BASE.replace("light_recovery", "light_recovry");
    let e = spec::parse(&typo).unwrap_err();
    assert!(e.to_string().contains("light_recovry"), "{e}");
    let short = BASE.replace("fractions = [0.4, 0.6]", "fractions = [1.0]");
    assert!(spec::parse(&short)
        .unwrap_err()
        .to_string()
        .contains("2 components but 1"));
    let outside = BASE.replace("heavy_key = \"toluene\"", "heavy_key = \"water\"");
    assert!(spec::parse(&outside)
        .unwrap_err()
        .to_string()
        .contains("water is not in the feed"));
    let one = BASE
        .replace("[\"benzene\", \"toluene\"]", "[\"benzene\"]")
        .replace("[0.4, 0.6]", "[1]");
    assert!(spec::parse(&one).is_err());
    let bad_e = BASE.replace(
        "light_recovery = 0.98",
        "light_recovery = 0.98\nmurphree = 1.5",
    );
    assert!(spec::parse(&bad_e).is_err());
    let no_flow = BASE.replace("\"100 kmol/h\"", "\"0 kmol/h\"");
    assert!(spec::parse(&no_flow).is_err());
}

#[test]
fn loading_a_missing_file_names_the_path() {
    let e = spec::load(std::path::Path::new("no/such/column.toml")).unwrap_err();
    assert!(e.to_string().contains("column.toml"), "{e}");
}

#[test]
fn the_example_reads() {
    let c = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    close(c.total_feed(), 250.0, 1e-12);
    close(c.p, 120.0, 1e-12);
    assert!(c.q().unwrap() > 1.0);
}

#[test]
fn reflux_resolves_against_the_minimum() {
    assert_eq!(parse_reflux("1.5x").unwrap().resolve(2.0), 3.0);
    assert_eq!(parse_reflux("4").unwrap().resolve(2.0), 4.0);
}

#[test]
fn optional_sections_set_the_tray_packing_and_site_defaults() {
    let c = spec::parse(BASE).unwrap();
    assert_eq!(c.trays, stillwright::spec::TraySettings::default());
    assert_eq!(c.packing.name, "pall 38");
    close(c.site.prices.steam, 25.0, 1e-12);
    let t = format!(
        "{BASE}\n[trays]\nspacing = \"24 in\"\nflood = 0.75\nopen = 0.08\n\n[packing]\nname = \"pall 50\"\nflood = 0.65\n\n[utilities]\nwater_in = \"25 C\"\nsteam_price = 30\npower_price = 0.2\n"
    );
    let c = spec::parse(&t).unwrap();
    close(c.trays.spacing, 0.6096, 1e-12);
    close(c.trays.flood, 0.75, 1e-12);
    assert_eq!(c.trays.open, Some(0.08));
    assert_eq!(c.trays.weir, 0.05);
    assert_eq!(c.packing.name, "pall 50");
    close(c.packing.flood, 0.65, 1e-12);
    close(c.site.prices.water_in, 298.15, 1e-12);
    close(c.site.prices.steam, 30.0, 1e-12);
    close(c.site.power_price, 0.2, 1e-12);
    close(c.site.prices.hours, 8000.0, 1e-12);
}

#[test]
fn a_mistyped_setting_is_named() {
    let t = format!("{BASE}\n[trays]\nspacng = \"600 mm\"\n");
    let e = spec::parse(&t).unwrap_err();
    assert!(e.to_string().contains("spacng"), "{e}");
    let t = format!("{BASE}\n[trays]\nspacing = \"wide\"\n");
    assert!(spec::parse(&t).is_err());
}

const FLOWS: &str = r#"
name = "by flows"
pressure = "1 atm"

[feed]
components = ["n-pentane", "n-hexane", "n-heptane"]
flows = [20, 50, 30]

[column]
light_key = "n-pentane"
heavy_key = "n-hexane"
light_recovery = 0.98
"#;

#[test]
fn a_feed_can_be_given_as_component_flows() {
    let c = spec::parse(FLOWS).unwrap();
    assert_eq!(c.feed, vec![20.0, 50.0, 30.0]);
    close(c.total_feed(), 100.0, 1e-12);
    close(c.z()[1], 0.5, 1e-12);
}

#[test]
fn a_feed_must_be_given_one_way_and_completely() {
    let both = FLOWS.replace(
        "flows = [20, 50, 30]",
        "flows = [20, 50, 30]\nflow = \"100 kmol/h\"\nfractions = [0.2, 0.5, 0.3]",
    );
    let e = spec::parse(&both).unwrap_err();
    assert!(e.to_string().contains("not both"), "{e}");
    let neither = FLOWS.replace("flows = [20, 50, 30]", "");
    assert!(spec::parse(&neither)
        .unwrap_err()
        .to_string()
        .contains("needs a flow"));
    let lonely = FLOWS.replace("flows = [20, 50, 30]", "flow = \"100 kmol/h\"");
    assert!(spec::parse(&lonely)
        .unwrap_err()
        .to_string()
        .contains("needs fractions"));
    let short = FLOWS.replace("flows = [20, 50, 30]", "flows = [20, 50]");
    assert!(spec::parse(&short)
        .unwrap_err()
        .to_string()
        .contains("3 components but 2 flows"));
    let negative = FLOWS.replace("flows = [20, 50, 30]", "flows = [20, -50, 30]");
    assert!(spec::parse(&negative)
        .unwrap_err()
        .to_string()
        .contains("negative"));
    let empty = FLOWS.replace("flows = [20, 50, 30]", "flows = [0, 0, 0]");
    assert!(spec::parse(&empty).is_err());
}

#[test]
fn flows_and_fractions_describe_the_same_column() {
    let a = spec::parse(FLOWS).unwrap();
    let b = spec::parse(&FLOWS.replace(
        "flows = [20, 50, 30]",
        "flow = \"100 kmol/h\"\nfractions = [0.2, 0.5, 0.3]",
    ))
    .unwrap();
    assert_eq!(a.feed, b.feed);
    let da = stillwright::design::run(&a).unwrap();
    let db = stillwright::design::run(&b).unwrap();
    close(da.stages, db.stages, 1e-12);
}
