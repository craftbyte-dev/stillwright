mod common;

use common::close;
use stillwright::activity::Activity;
use stillwright::component;
use stillwright::design::{self, Method};
use stillwright::spec;
use stillwright::vle::Mixture;

fn load(name: &str) -> spec::Column {
    spec::load(std::path::Path::new(&format!("examples/{name}.toml"))).unwrap()
}

#[test]
fn a_binary_is_stepped_by_mccabe_thiele() {
    let col = load("benzene-toluene");
    let d = design::run(&col).unwrap();
    assert_eq!(d.method, Method::McCabeThiele);
    assert!(!d.steps.is_empty());
    close(d.d[0] / col.feed[0], 0.99, 1e-9);
    close(d.b[1] / col.feed[1], 0.985, 1e-9);
    close(d.reflux, 1.3 * d.reflux_min, 1e-12);
    close(d.distillate() + d.bottoms(), col.total_feed(), 1e-9);
    assert!(d.duties.reboiler > d.duties.condenser);
}

#[test]
fn a_larger_feed_takes_the_shortcut() {
    let col = load("depentaniser");
    let d = design::run(&col).unwrap();
    assert_eq!(d.method, Method::Shortcut);
    assert!(d.steps.is_empty());
    close(d.d[1] / col.feed[1], 0.98, 1e-9);
    close(d.b[2] / col.feed[2], 0.99, 1e-9);
    assert!(d.stages > d.nmin && d.feed_stage > 1);
    close(d.v - d.l, d.distillate(), 1e-9);
    close(d.l_strip - d.v_strip, d.bottoms(), 1e-9);
}

#[test]
fn the_binary_targets_follow_from_the_recoveries() {
    let col = load("benzene-toluene");
    let (xd, xb) = design::binary_targets(&col);
    let d_b = 110.0 * 0.99;
    let d_t = 140.0 * 0.015;
    close(xd, d_b / (d_b + d_t), 1e-12);
    close(xb, 1.1 / (1.1 + 137.9), 1e-12);
}

#[test]
fn a_binary_listed_heavy_first_gives_the_same_column() {
    let col = load("benzene-toluene");
    let text = std::fs::read_to_string("examples/benzene-toluene.toml")
        .unwrap()
        .replace("[\"benzene\", \"toluene\"]", "[\"toluene\", \"benzene\"]")
        .replace("[0.44, 0.56]", "[0.56, 0.44]");
    let flipped = spec::parse(&text).unwrap();
    let a = design::run(&col).unwrap();
    let b = design::run(&flipped).unwrap();
    close(a.stages, b.stages, 1e-9);
    close(a.d[0], b.d[1], 1e-9);
    close(a.duties.reboiler, b.duties.reboiler, 1e-9);
    assert_eq!(a.whole_stages(), b.whole_stages());
}

#[test]
fn reordering_a_mixture_carries_its_model() {
    let m = Mixture::with_builtin(component::find_all(&["ethanol", "water"]).unwrap());
    let r = m.reordered(&[1, 0]);
    assert_eq!(r.components[0].name, "water");
    let x = [0.3, 0.7];
    let g = m.gamma(&x, 350.0);
    let gr = r.gamma(&[0.7, 0.3], 350.0);
    close(g[0], gr[1], 1e-12);
    close(g[1], gr[0], 1e-12);
    let comps = component::find_all(&["methanol", "ethanol", "water"]).unwrap();
    let n = Activity::Nrtl {
        b: vec![
            vec![0.0, 10.0, 20.0],
            vec![30.0, 0.0, 40.0],
            vec![50.0, 60.0, 0.0],
        ],
        alpha: vec![vec![0.3; 3]; 3],
    };
    let m = Mixture::new(comps, n).unwrap();
    let r = m.reordered(&[2, 0, 1]);
    let g = m.gamma(&[0.2, 0.3, 0.5], 350.0);
    let gr = r.gamma(&[0.5, 0.2, 0.3], 350.0);
    close(g[2], gr[0], 1e-12);
    close(g[0], gr[1], 1e-12);
}

#[test]
fn a_partial_condenser_moves_a_stage_out_of_the_shell() {
    let text = std::fs::read_to_string("examples/benzene-toluene.toml")
        .unwrap()
        .replace(
            "reflux = \"1.3x\"",
            "reflux = \"1.3x\"\ncondenser = \"partial\"",
        );
    let partial = spec::parse(&text).unwrap();
    assert!(partial.partial_condenser);
    let d = design::run(&partial).unwrap();
    close(d.shell_stages(), d.stages - 1.0, 1e-12);
    assert_eq!(d.shell_feed_stage(), d.feed_stage - 1);
    let total = design::run(&load("benzene-toluene")).unwrap();
    assert!(d.duties.condenser < total.duties.condenser);
    close(total.shell_stages(), total.stages, 1e-12);
    let bad = text.replace("\"partial\"", "\"sideways\"");
    assert!(spec::parse(&bad)
        .unwrap_err()
        .to_string()
        .contains("total or partial"));
}

#[test]
fn live_steam_takes_the_place_of_the_reboiler() {
    let col = load("methanol-stripper");
    assert!(col.open_steam);
    let d = design::run(&col).unwrap();
    assert!(d.steam > 0.0);
    assert_eq!(d.duties.reboiler, 0.0);
    // the steam condenses into the bottoms
    close(
        d.distillate() + d.bottoms(),
        col.total_feed() + d.steam,
        1e-9,
    );
    // every stage is a tray, so the shell holds one more than the stage count would say
    close(d.shell_stages(), d.stages + 1.0, 1e-12);
    let boiled = col.clone();
    let boiled = spec::Column {
        open_steam: false,
        ..boiled
    };
    let r = design::run(&boiled).unwrap();
    assert_eq!(r.steam, 0.0);
    assert!(r.duties.reboiler > 0.0);
}

#[test]
fn live_steam_needs_a_binary_with_the_steam_listed_second() {
    let text = std::fs::read_to_string("examples/methanol-stripper.toml").unwrap();
    let flipped = text
        .replace("[\"methanol\", \"water\"]", "[\"water\", \"methanol\"]")
        .replace("[0.3, 0.7]", "[0.7, 0.3]");
    let e = design::run(&spec::parse(&flipped).unwrap()).unwrap_err();
    assert!(e.to_string().contains("list it second"), "{e}");
    let odd = text.replace("stripping = \"steam\"", "stripping = \"magic\"");
    assert!(spec::parse(&odd)
        .unwrap_err()
        .to_string()
        .contains("reboiler or by steam"));
    let three = std::fs::read_to_string("examples/acetone-recovery.toml")
        .unwrap()
        .replace(
            "reflux = \"1.4x\"",
            "reflux = \"1.4x\"\nstripping = \"steam\"",
        );
    assert!(spec::parse(&three)
        .unwrap_err()
        .to_string()
        .contains("binaries only"));
}
