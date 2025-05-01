mod common;

use common::close;
use stillwright::energy::Duties;
use stillwright::utilities::{self, Prices, LEVELS};

fn duties(t_reboiler_c: f64, t_condenser_c: f64) -> Duties {
    Duties {
        condenser: 1000.0,
        reboiler: 1100.0,
        t_condenser_in: t_condenser_c + 273.15 + 1.0,
        t_condenser_out: t_condenser_c + 273.15,
        t_reboiler: t_reboiler_c + 273.15,
    }
}

#[test]
fn steam_saturation_matches_the_tables() {
    // 4.5 bar absolute saturates at 147.9 C, 11 bar at 184.1 C, 41 bar at 252 C
    let t = |p: f64| utilities::steam_temperature(p) - 273.15;
    assert!((t(451.3) - 147.9).abs() < 1.0, "{}", t(451.3));
    assert!((t(1101.3) - 184.1).abs() < 1.0, "{}", t(1101.3));
    assert!((t(4101.3) - 252.0).abs() < 1.5, "{}", t(4101.3));
    close(utilities::steam_temperature(101.325), 373.15, 2e-3);
}

#[test]
fn steam_latent_heat_matches_the_tables() {
    // 2257 kJ/kg at 100 C and about 2120 kJ/kg at 148 C
    close(utilities::steam_latent_heat(373.15), 2257.0, 0.001);
    let h = utilities::steam_latent_heat(421.0);
    assert!((h - 2120.0).abs() < 40.0, "{h}");
    assert_eq!(utilities::steam_latent_heat(700.0), 0.0);
}

#[test]
fn the_steam_levels_rise_in_temperature() {
    for w in LEVELS.windows(2) {
        assert!(w[1].temperature() > w[0].temperature());
    }
}

#[test]
fn a_cool_reboiler_takes_low_pressure_steam() {
    let u = utilities::draw(&duties(110.0, 80.0), Prices::default()).unwrap();
    assert_eq!(u.steam_level.unwrap().name, "low pressure steam");
    // 1100 kW at about 2120 kJ/kg is near 1870 kg/h
    assert!((u.steam - 1870.0).abs() < 40.0, "{}", u.steam);
    // 1000 kW over a 10 K rise is 86 m3/h of water
    close(u.water, 1000.0 / 41.8 * 3600.0 / 995.0, 1e-12);
    assert!(u.notes.is_empty());
    let want = 8000.0 * (u.steam / 1000.0 * 25.0 + u.water * 0.05);
    close(u.cost, want, 1e-12);
}

#[test]
fn hotter_bottoms_climb_the_steam_levels_and_then_need_a_heater() {
    let mp = utilities::draw(&duties(165.0, 80.0), Prices::default()).unwrap();
    assert_eq!(mp.steam_level.unwrap().name, "medium pressure steam");
    let hp = utilities::draw(&duties(220.0, 80.0), Prices::default()).unwrap();
    assert_eq!(hp.steam_level.unwrap().name, "high pressure steam");
    let fired = utilities::draw(&duties(280.0, 80.0), Prices::default()).unwrap();
    assert!(fired.steam_level.is_none());
    assert_eq!(fired.steam, 0.0);
    assert!(fired.notes[0].contains("fired heater"), "{:?}", fired.notes);
}

#[test]
fn a_cold_overhead_needs_a_refrigerant() {
    let u = utilities::draw(&duties(110.0, 25.0), Prices::default()).unwrap();
    assert!(
        u.notes.iter().any(|n| n.contains("refrigerant")),
        "{:?}",
        u.notes
    );
    let bad = Prices {
        water_rise: 0.0,
        ..Prices::default()
    };
    assert!(utilities::draw(&duties(110.0, 80.0), bad).is_err());
}
