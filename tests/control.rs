mod common;

use stillwright::control;
use stillwright::design;
use stillwright::rigorous::Setup;
use stillwright::spec;

fn column() -> (spec::Column, Setup) {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let s = Setup::from_design(&col, &d, 0.7);
    (col, s)
}

#[test]
fn the_setup_follows_the_design() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let s = Setup::from_design(&col, &d, 0.5);
    assert_eq!(s.stages, d.whole_stages() + 1);
    assert_eq!(s.feed_stage, d.feed_stage + 1);
    assert_eq!(s.distillate, d.distillate());
    assert_eq!(s.p_drop, 0.5);
    assert!(s.side.is_none());
}

#[test]
fn more_distillate_drags_heavy_material_up_and_warms_the_trays() {
    let (col, s) = column();
    let c = control::choose(&col.mix, &s, 0.005).unwrap();
    assert_eq!(c.stages.len(), s.stages - 2);
    assert!(c.stages.iter().all(|st| st.gain >= -1e-6), "{:?}", c.stages);
    let best = c.stages.iter().find(|st| st.stage == c.by_gain).unwrap();
    assert!(best.gain > 0.5, "{best:?}");
    // the steepest and most sensitive trays sit away from the pure ends
    assert!(c.by_slope > 2 && c.by_slope < s.stages - 1);
    assert!(c.by_gain > 2 && c.by_gain < s.stages - 1);
}

#[test]
fn a_large_nudge_is_refused() {
    let (col, s) = column();
    assert!(control::choose(&col.mix, &s, 0.2).is_err());
    assert!(control::choose(&col.mix, &s, 0.0).is_err());
}
