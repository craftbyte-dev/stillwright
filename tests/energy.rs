mod common;

use common::close;
use stillwright::component;
use stillwright::energy::{self, Stream};
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

fn streams() -> (Stream, Stream, Stream) {
    (
        Stream {
            flow: 100.0,
            z: vec![0.5, 0.5],
        },
        Stream {
            flow: 50.0,
            z: vec![0.95, 0.05],
        },
        Stream {
            flow: 50.0,
            z: vec![0.05, 0.95],
        },
    )
}

#[test]
fn the_condenser_takes_the_top_vapour_to_liquid() {
    let m = bt();
    let (f, d, b) = streams();
    let duty = energy::duties(&m, &f, 1.0, &d, &b, 2.0, 101.325).unwrap();
    // 150 kmol/h of nearly pure benzene vapour at about 30.9 MJ/kmol: near 1290 kW
    assert!(
        duty.condenser > 1250.0 && duty.condenser < 1330.0,
        "{}",
        duty.condenser
    );
    assert!(duty.t_condenser_in > duty.t_condenser_out);
    assert!(duty.t_reboiler > duty.t_condenser_in);
}

#[test]
fn a_saturated_liquid_feed_needs_a_reboiler_close_to_the_condenser() {
    let m = bt();
    let (f, d, b) = streams();
    let duty = energy::duties(&m, &f, 1.0, &d, &b, 2.0, 101.325).unwrap();
    let ratio = duty.reboiler / duty.condenser;
    // toluene's larger heat of vaporisation and the sensible heat lift the reboiler a little
    assert!(ratio > 1.0 && ratio < 1.15, "{ratio}");
}

#[test]
fn a_vapour_feed_moves_duty_from_the_reboiler() {
    let m = bt();
    let (f, d, b) = streams();
    let liquid = energy::duties(&m, &f, 1.0, &d, &b, 2.0, 101.325).unwrap();
    let vapour = energy::duties(&m, &f, 0.0, &d, &b, 2.0, 101.325).unwrap();
    close(liquid.condenser, vapour.condenser, 1e-12);
    let drop = liquid.reboiler - vapour.reboiler;
    // one feed's worth of vaporisation, about 100 kmol/h at 32 MJ/kmol
    assert!(drop > 800.0 && drop < 950.0, "{drop}");
}

#[test]
fn the_balance_closes_around_the_column() {
    use stillwright::thermo;
    let m = bt();
    let (f, d, b) = streams();
    let duty = energy::duties(&m, &f, 1.0, &d, &b, 3.0, 101.325).unwrap();
    let hf = thermo::liquid(&m, &f.z, m.bubble_t(&f.z, 101.325).unwrap().t);
    let hd = thermo::liquid(&m, &d.z, m.bubble_t(&d.z, 101.325).unwrap().t);
    let hb = thermo::liquid(&m, &b.z, m.bubble_t(&b.z, 101.325).unwrap().t);
    let into = f.flow * hf / 3600.0 + duty.reboiler;
    let leaving = d.flow * hd / 3600.0 + b.flow * hb / 3600.0 + duty.condenser;
    close(into, leaving, 1e-9);
}

#[test]
fn more_reflux_costs_duty_at_both_ends() {
    let m = bt();
    let (f, d, b) = streams();
    let low = energy::duties(&m, &f, 1.0, &d, &b, 1.5, 101.325).unwrap();
    let high = energy::duties(&m, &f, 1.0, &d, &b, 3.0, 101.325).unwrap();
    close(
        high.condenser - low.condenser,
        high.reboiler - low.reboiler,
        1e-9,
    );
    assert!(energy::duties(&m, &f, 1.0, &d, &b, -1.0, 101.325).is_err());
}

#[test]
fn a_stream_from_flows_keeps_its_fractions() {
    let s = Stream::from_flows(&[30.0, 10.0]);
    assert_eq!(s.flow, 40.0);
    assert_eq!(s.z, vec![0.75, 0.25]);
    assert_eq!(Stream::from_flows(&[0.0, 0.0]).z, vec![0.0, 0.0]);
}

#[test]
fn a_partial_condenser_condenses_only_the_reflux() {
    let m = bt();
    let (f, d, b) = streams();
    let total = energy::duties(&m, &f, 1.0, &d, &b, 2.0, 101.325).unwrap();
    let partial = energy::duties_partial(&m, &f, 1.0, &d, &b, 2.0, 101.325).unwrap();
    // reflux 100 of the 150 kmol/h top vapour is condensed: about two thirds of the duty
    let ratio = partial.condenser / total.condenser;
    assert!(ratio > 0.6 && ratio < 0.72, "{ratio}");
    // the vapour distillate carries its heat out, so the reboiler duty is unchanged
    assert!((partial.reboiler - total.reboiler).abs() / total.reboiler < 0.02);
    // the drum sits at the distillate's dew point, warmer than its bubble point
    assert!(partial.t_condenser_out > total.t_condenser_out);
    assert!(energy::duties_partial(&m, &f, 1.0, &d, &b, -1.0, 101.325).is_err());
}
