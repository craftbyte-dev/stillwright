mod common;

use stillwright::check::{self, Severity};
use stillwright::spec;

const BASE: &str = r#"
name = "review"
pressure = "1.2 bar"

[feed]
flow = "250 kmol/h"
components = ["benzene", "toluene"]
fractions = [0.44, 0.56]

[column]
light_key = "benzene"
heavy_key = "toluene"
light_recovery = 0.99
reflux = "1.3x"
"#;

fn findings(text: &str) -> Vec<check::Finding> {
    check::check(&spec::parse(text).unwrap()).unwrap()
}

fn has(found: &[check::Finding], severity: Severity, words: &str) -> bool {
    found
        .iter()
        .any(|f| f.severity == severity && f.message.contains(words))
}

#[test]
fn a_plain_splitter_has_no_warnings() {
    let f = findings(BASE);
    assert!(f.iter().all(|f| f.severity == Severity::Note), "{f:?}");
}

#[test]
fn a_polar_mixture_left_ideal_is_flagged() {
    let t = BASE
        .replace("[\"benzene\", \"toluene\"]", "[\"water\", \"toluene\"]")
        .replace("light_key = \"benzene\"", "light_key = \"water\"")
        .replace(
            "reflux = \"1.3x\"",
            "reflux = \"1.3x\"\n\n[model]\nkind = \"ideal\"",
        );
    let f = findings(&t);
    assert!(has(&f, Severity::Warning, "give a model"), "{f:?}");
}

#[test]
fn a_reflux_hard_on_the_minimum_is_a_warning_and_a_generous_one_a_note() {
    // the minimum for this column is 1.531, so 1.58 is three percent above it
    let tight = findings(&BASE.replace("reflux = \"1.3x\"", "reflux = \"1.58\""));
    assert!(
        has(&tight, Severity::Warning, "times the minimum"),
        "{tight:?}"
    );
    let loose = findings(&BASE.replace("reflux = \"1.3x\"", "reflux = \"3x\""));
    assert!(
        has(&loose, Severity::Note, "more energy than usual"),
        "{loose:?}"
    );
}

#[test]
fn a_reflux_below_the_minimum_cannot_be_designed() {
    let f = findings(&BASE.replace("reflux = \"1.3x\"", "reflux = \"0.5\""));
    assert!(has(&f, Severity::Warning, "cannot be designed"), "{f:?}");
}

#[test]
fn a_vacuum_column_overhead_is_too_cold_for_water() {
    let f = findings(&BASE.replace("pressure = \"1.2 bar\"", "pressure = \"15 kPa\""));
    assert!(
        has(&f, Severity::Warning, "too cold for cooling water"),
        "{f:?}"
    );
}

#[test]
fn close_boiling_keys_are_a_superfractionator() {
    let t = BASE
        .replace(
            "[\"benzene\", \"toluene\"]",
            "[\"ethylbenzene\", \"p-xylene\"]",
        )
        .replace("light_key = \"benzene\"", "light_key = \"ethylbenzene\"")
        .replace("heavy_key = \"toluene\"", "heavy_key = \"p-xylene\"")
        .replace("light_recovery = 0.99", "light_recovery = 0.9");
    let f = findings(&t);
    assert!(has(&f, Severity::Warning, "superfractionator"), "{f:?}");
}

#[test]
fn a_component_between_the_keys_and_a_trace_are_noted() {
    let t = BASE
        .replace(
            "[\"benzene\", \"toluene\"]",
            "[\"n-hexane\", \"cyclohexane\", \"n-heptane\", \"n-octane\"]",
        )
        .replace("[0.44, 0.56]", "[0.4, 0.2, 0.39995, 0.00005]")
        .replace("light_key = \"benzene\"", "light_key = \"n-hexane\"")
        .replace("heavy_key = \"toluene\"", "heavy_key = \"n-heptane\"")
        .replace("light_recovery = 0.99", "light_recovery = 0.95");
    let f = findings(&t);
    assert!(
        has(&f, Severity::Note, "cyclohexane boils between the keys"),
        "{f:?}"
    );
    assert!(has(&f, Severity::Note, "n-octane is only a trace"), "{f:?}");
}

#[test]
fn warnings_come_before_notes() {
    let f = findings(&BASE.replace("pressure = \"1.2 bar\"", "pressure = \"15 kPa\""));
    let first_note = f
        .iter()
        .position(|f| f.severity == Severity::Note)
        .unwrap_or(f.len());
    assert!(f[first_note..].iter().all(|f| f.severity == Severity::Note));
}
