mod common;

use common::close;
use stillwright::component;
use stillwright::swing::{self, Products};
use stillwright::vle::Mixture;

fn ethanol_water() -> Mixture {
    Mixture::with_builtin(component::find_all(&["ethanol", "water"]).unwrap())
}

#[test]
fn the_scheme_balances_around_both_columns() {
    let m = ethanol_water();
    let p = Products::default();
    let w = swing::evaluate(&m, 0.1, 20.0, 1000.0, p).unwrap();
    // the low pressure azeotrope is the richer, so that column takes the feed
    assert_eq!(w.p_first, 20.0);
    assert!(w.azeotrope_first > w.azeotrope_second);
    close(w.heavy_product + w.light_product, 1.0, 1e-12);
    close(
        w.heavy_product * p.heavy + w.light_product * p.light,
        0.1,
        1e-12,
    );
    // around the second column
    close(w.transfer, w.recycle + w.light_product, 1e-12);
    close(
        w.transfer * w.xd_first,
        w.recycle * w.xd_second + w.light_product * p.light,
        1e-12,
    );
}

#[test]
fn the_order_of_the_pressures_does_not_matter() {
    let m = ethanol_water();
    let a = swing::evaluate(&m, 0.1, 20.0, 1000.0, Products::default()).unwrap();
    let b = swing::evaluate(&m, 0.1, 1000.0, 20.0, Products::default()).unwrap();
    assert_eq!(a, b);
}

#[test]
fn a_wider_swing_needs_less_recycle() {
    let m = ethanol_water();
    let narrow = swing::evaluate(&m, 0.1, 101.325, 1000.0, Products::default()).unwrap();
    let wide = swing::evaluate(&m, 0.1, 20.0, 1000.0, Products::default()).unwrap();
    assert!(
        wide.recycle < narrow.recycle,
        "{} {}",
        wide.recycle,
        narrow.recycle
    );
}

#[test]
fn a_pair_without_an_azeotrope_or_with_too_little_swing_is_refused() {
    let none = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let e = swing::evaluate(&none, 0.3, 50.0, 500.0, Products::default()).unwrap_err();
    assert!(e.to_string().contains("no azeotrope"), "{e}");
    let m = ethanol_water();
    let e = swing::evaluate(&m, 0.1, 101.325, 120.0, Products::default()).unwrap_err();
    assert!(e.to_string().contains("too little to swing"), "{e}");
    assert!(swing::evaluate(&m, 0.95, 20.0, 1000.0, Products::default()).is_err());
}
