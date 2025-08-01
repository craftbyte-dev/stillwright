mod common;

use common::close;
use stillwright::units::{self, Kind};
use stillwright::Error;

#[test]
fn temperatures_read_on_every_scale() {
    close(units::temperature("80 C").unwrap(), 353.15, 1e-12);
    close(units::temperature("353.15K").unwrap(), 353.15, 1e-12);
    close(units::temperature("212 F").unwrap(), 373.15, 1e-12);
    close(units::temperature("671.67 R").unwrap(), 373.15, 1e-9);
    close(units::temperature("-40 degF").unwrap(), 233.15, 1e-12);
}

#[test]
fn a_temperature_below_absolute_zero_is_refused() {
    assert!(matches!(units::temperature("-300 C"), Err(Error::Range(_))));
    assert!(matches!(units::temperature("0 K"), Err(Error::Range(_))));
}

#[test]
fn gauge_pressures_add_an_atmosphere() {
    close(units::pressure("0 psig").unwrap(), 101.325, 1e-12);
    close(units::pressure("1 barg").unwrap(), 201.325, 1e-12);
    close(units::pressure("14.696 psia").unwrap(), 101.325, 1e-4);
    close(units::pressure("760 mmHg").unwrap(), 101.325, 1e-12);
    close(units::pressure("1.5 bar").unwrap(), 150.0, 1e-12);
    close(units::pressure("200 mbar").unwrap(), 20.0, 1e-12);
    close(units::pressure("0.5 MPa").unwrap(), 500.0, 1e-12);
}

#[test]
fn a_vacuum_deeper_than_perfect_is_refused() {
    assert!(matches!(units::pressure("-1 bar"), Err(Error::Range(_))));
    assert!(matches!(units::pressure("-20 psig"), Err(Error::Range(_))));
}

#[test]
fn flows_lengths_and_duties() {
    close(units::molar_flow("100 lbmol/h").unwrap(), 45.359237, 1e-12);
    close(units::molar_flow("1 mol/s").unwrap(), 3.6, 1e-12);
    close(units::length("24 in").unwrap(), 0.6096, 1e-12);
    close(units::length("610mm").unwrap(), 0.61, 1e-12);
    close(units::duty("1 MMBtu/h").unwrap(), 293.0711, 1e-6);
    close(units::duty("2.5 MW").unwrap(), 2500.0, 1e-12);
}

#[test]
fn numbers_with_exponents_and_signs_split_cleanly() {
    assert_eq!(units::split_quantity("1.5e3 Pa"), Some((1500.0, "Pa")));
    assert_eq!(units::split_quantity("-4.5E-1kPa"), Some((-0.45, "kPa")));
    assert_eq!(units::split_quantity("  12  C "), Some((12.0, "C")));
    assert_eq!(units::split_quantity("C 12"), None);
    assert_eq!(units::split_quantity(""), None);
}

#[test]
fn unknown_units_name_the_quantity() {
    let e = units::pressure("3 furlongs").unwrap_err();
    assert_eq!(
        e,
        Error::Unit {
            what: "a pressure",
            unit: "furlongs".into()
        }
    );
    assert!(matches!(
        units::temperature("hot"),
        Err(Error::Parse { .. })
    ));
}

#[test]
fn the_kind_is_guessed_from_a_bare_unit() {
    assert_eq!(Kind::of_unit("F"), Some(Kind::Temperature));
    assert_eq!(Kind::of_unit("psig"), Some(Kind::Pressure));
    assert_eq!(Kind::of_unit("lbmol/h"), Some(Kind::MolarFlow));
    assert_eq!(Kind::of_unit("ft"), Some(Kind::Length));
    assert_eq!(Kind::of_unit("kW"), Some(Kind::Duty));
    assert_eq!(Kind::of_unit("parsec"), None);
}

#[test]
fn conversion_handles_the_offset_scales() {
    close(units::convert("100 C", "F").unwrap(), 212.0, 1e-9);
    close(units::convert("-40 C", "F").unwrap(), -40.0, 1e-9);
    close(units::convert("300 K", "C").unwrap(), 26.85, 1e-9);
    close(units::convert("2 barg", "psig").unwrap(), 29.0075, 1e-5);
    close(units::convert("1 atm", "kPa").unwrap(), 101.325, 1e-12);
    close(units::convert("10 ft", "m").unwrap(), 3.048, 1e-12);
    close(
        units::convert("1000 kW", "MMBtu/h").unwrap(),
        3.412142,
        1e-6,
    );
}

#[test]
fn conversion_across_kinds_is_refused() {
    assert!(units::convert("10 ft", "C").is_err());
    assert!(units::convert("10 ft", "marks").is_err());
}

#[test]
fn pressure_differences_allow_zero_and_ignore_gauge() {
    assert_eq!(units::pressure_difference("0 kPa").unwrap(), 0.0);
    close(
        units::pressure_difference("0.1 psi").unwrap(),
        0.6894757,
        1e-9,
    );
    close(
        units::pressure_difference("1 inH2O").unwrap(),
        0.249089,
        1e-12,
    );
    close(
        units::pressure_difference("100 mmH2O").unwrap(),
        0.980665,
        1e-12,
    );
    close(units::pressure_difference("7 mbar").unwrap(), 0.7, 1e-12);
    assert!(units::pressure_difference("1 psig").is_err());
    assert!(units::pressure_difference("-1 kPa").is_err());
}

#[test]
fn amounts_read_in_moles() {
    close(units::amount("50 kmol").unwrap(), 50.0, 1e-12);
    close(units::amount("2500 mol").unwrap(), 2.5, 1e-12);
    close(units::amount("10 lbmol").unwrap(), 4.5359237, 1e-12);
    assert!(units::amount("-1 kmol").is_err());
    assert!(units::amount("3 kg").is_err());
}

#[test]
fn reports_write_in_either_system() {
    use stillwright::units::System;
    let si = System::Si;
    let us = System::Us;
    assert_eq!(si.temperature(373.15, 1), "100.0 C");
    assert_eq!(us.temperature(373.15, 1), "212.0 F");
    assert_eq!(si.pressure(101.325), "101.325 kPa");
    assert_eq!(us.pressure(101.325), "14.7 psia");
    assert_eq!(si.flow(45.359237), "45.3592 kmol/h");
    assert_eq!(us.flow(45.359237), "100 lbmol/h");
    assert_eq!(us.duty(293.0711), "1.000 MMBtu/h");
    assert_eq!(si.duty(2711.3), "2711 kW");
    assert_eq!(us.length(0.3048), "1 ft");
    assert_eq!(si.length(1.9), "1.9 m");
    assert_eq!(us.water(1.0), "4 gpm");
    assert_eq!(us.mass_flow(453.59237), "1000 lb/h");
    assert_eq!(System::default(), System::Si);
}

#[test]
fn pressure_drops_read_in_either_system() {
    use stillwright::units::System;
    assert_eq!(System::Si.pressure_drop(3400.0), "3.4 kPa");
    assert_eq!(System::Us.pressure_drop(6894.757), "1.00 psi");
    assert_eq!(System::Si.pressure_drop(0.0), "0.0 kPa");
}
