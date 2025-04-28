mod common;

use common::close;
use stillwright::design;
use stillwright::efficiency::{self, Allowances};
use stillwright::spec;

#[test]
fn oconnell_matches_the_correlation_and_caps_at_one() {
    close(efficiency::oconnell_value(1.0), 0.492, 1e-12);
    close(
        efficiency::oconnell_value(0.5),
        0.492 * 0.5f64.powf(-0.245),
        1e-12,
    );
    assert_eq!(efficiency::oconnell_value(0.01), 1.0);
    assert!(efficiency::oconnell_value(5.0) < efficiency::oconnell_value(1.0));
}

#[test]
fn the_benzene_column_has_a_typical_efficiency() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let e = efficiency::oconnell(&col, &d).unwrap();
    // alpha about 2.4 and viscosity about 0.27 give an efficiency near 0.6
    assert!(e.alpha > 2.2 && e.alpha < 2.6, "{}", e.alpha);
    assert!(e.viscosity > 0.2 && e.viscosity < 0.35, "{}", e.viscosity);
    assert!(e.overall > 0.5 && e.overall < 0.7, "{}", e.overall);
}

#[test]
fn lewis_reduces_to_murphree_at_lambda_one() {
    close(efficiency::lewis(0.7, 1.0), 0.7, 1e-12);
    // above one the overall efficiency exceeds the Murphree, below one it falls short
    assert!(efficiency::lewis(0.7, 2.0) > 0.7);
    assert!(efficiency::lewis(0.7, 0.5) < 0.7);
    close(
        efficiency::lewis(0.7, 2.0),
        (1.7f64).ln() / 2f64.ln(),
        1e-12,
    );
}

#[test]
fn real_trays_leave_out_the_reboiler() {
    let h = efficiency::height(11.0, 5, 0.5, 0.6, Allowances::default()).unwrap();
    assert_eq!(h.trays, 20);
    assert_eq!(h.feed_tray, 9);
    close(h.height, 19.0 * 0.6 + 1.2 + 1.8 + 0.3, 1e-12);
    // a fractional stage still takes a whole tray
    let h = efficiency::height(10.2, 5, 1.0, 0.6, Allowances::default()).unwrap();
    assert_eq!(h.trays, 10);
    assert!(efficiency::height(10.0, 5, 0.0, 0.6, Allowances::default()).is_err());
    assert!(efficiency::height(10.0, 5, 1.2, 0.6, Allowances::default()).is_err());
}

#[test]
fn the_feed_tray_never_passes_the_bottom() {
    let h = efficiency::height(3.0, 3, 0.9, 0.6, Allowances::default()).unwrap();
    assert!(h.feed_tray <= h.trays);
    let h = efficiency::height(5.0, 0, 0.9, 0.6, Allowances::default()).unwrap();
    assert_eq!(h.feed_tray, 1);
}
