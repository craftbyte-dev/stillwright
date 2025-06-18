mod common;

use common::run;

fn parse(text: &str) -> serde_json::Value {
    serde_json::from_str(text).unwrap_or_else(|e| panic!("{e}: {text}"))
}

#[test]
fn design_prints_json_with_the_component_order() {
    let (code, text) = run(&["design", "examples/depentaniser.toml", "--json"]);
    assert_eq!(code, 0, "{text}");
    let v = parse(&text);
    assert_eq!(v["name"], "Light naphtha depentaniser");
    assert_eq!(v["components"][1], "n-pentane");
    assert_eq!(v["result"]["method"], "shortcut");
    let d = v["result"]["d"].as_array().unwrap();
    assert_eq!(d.len(), 4);
    let reflux = v["result"]["reflux"].as_f64().unwrap();
    let rmin = v["result"]["reflux_min"].as_f64().unwrap();
    assert!((reflux / rmin - 1.25).abs() < 1e-9);
    assert!(v["result"]["duties"]["reboiler"].as_f64().unwrap() > 0.0);
}

#[test]
fn a_binary_design_carries_its_steps() {
    let (code, text) = run(&["design", "examples/benzene-toluene.toml", "--json"]);
    assert_eq!(code, 0, "{text}");
    let v = parse(&text);
    assert_eq!(v["result"]["method"], "mccabe_thiele");
    assert!(!v["result"]["steps"].as_array().unwrap().is_empty());
}

#[test]
fn rigorous_prints_the_profile_as_json() {
    let (code, text) = run(&["rigorous", "examples/benzene-toluene.toml", "--json"]);
    assert_eq!(code, 0, "{text}");
    let v = parse(&text);
    let t = v["result"]["t"].as_array().unwrap();
    let x = v["result"]["x"].as_array().unwrap();
    assert_eq!(t.len(), x.len());
    assert_eq!(x[0].as_array().unwrap().len(), 2);
    assert!(v["result"]["iterations"].as_u64().unwrap() > 0);
}

#[test]
fn json_and_steps_do_not_mix() {
    let (code, _) = run(&[
        "design",
        "examples/benzene-toluene.toml",
        "--json",
        "--steps",
    ]);
    assert_eq!(code, 2);
}
