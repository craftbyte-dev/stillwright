mod common;

use common::close;
use stillwright::design;
use stillwright::preheat;
use stillwright::spec;

fn cold() -> spec::Column {
    let text = std::fs::read_to_string("examples/benzene-toluene.toml")
        .unwrap()
        .replace("temperature = \"85 C\"", "temperature = \"40 C\"");
    spec::parse(&text).unwrap()
}

#[test]
fn preheating_lowers_q_and_the_reboiler_duty() {
    let col = cold();
    let d = design::run(&col).unwrap();
    let h = preheat::evaluate(&col, &d, 10.0, 0.5).unwrap();
    assert!(h.q_after < h.q_before, "{} {}", h.q_after, h.q_before);
    assert!(h.saved > 0.0);
    // most of the heat recovered comes off the reboiler
    assert!(
        h.saved > 0.6 * h.duty && h.saved < 1.2 * h.duty,
        "{} {}",
        h.saved,
        h.duty
    );
    assert!(h.feed_out > h.feed_in && h.bottoms_out < h.bottoms_in);
    assert!(h.bottoms_out >= h.feed_in + 10.0 - 1e-9);
    assert!(h.area > 0.0);
}

#[test]
fn the_feed_never_passes_its_bubble_point() {
    let col = cold();
    let d = design::run(&col).unwrap();
    let h = preheat::evaluate(&col, &d, 2.0, 0.5).unwrap();
    let bubble = col.mix.bubble_t(&col.z(), col.p).unwrap().t;
    assert!(h.feed_out <= bubble + 1e-6, "{} {bubble}", h.feed_out);
    if (h.feed_out - bubble).abs() < 1e-6 {
        close(h.q_after, 1.0, 1e-6);
    }
}

#[test]
fn a_feed_at_its_bubble_point_or_without_a_temperature_is_refused() {
    let warm = std::fs::read_to_string("examples/benzene-toluene.toml")
        .unwrap()
        .replace("temperature = \"85 C\"", "temperature = \"99.7 C\"");
    let col = spec::parse(&warm).unwrap();
    let d = design::run(&col).unwrap();
    assert!(preheat::evaluate(&col, &d, 10.0, 0.5).is_err());
    let col = spec::load(std::path::Path::new("examples/depentaniser.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let e = preheat::evaluate(&col, &d, 10.0, 0.5).unwrap_err();
    assert!(e.to_string().contains("feed temperature"), "{e}");
    assert!(preheat::evaluate(&cold(), &design::run(&cold()).unwrap(), 0.0, 0.5).is_err());
}
