mod common;

use common::close;
use stillwright::component;
use stillwright::rigorous::{self, Setup};
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

fn setup() -> Setup {
    Setup {
        stages: 14,
        feed_stage: 7,
        feed: 100.0,
        z: vec![0.5, 0.5],
        q: 1.0,
        distillate: 50.0,
        reflux: 2.0,
        p_top: 101.325,
        p_drop: 0.0,
        murphree: 1.0,
        side: None,
    }
}

#[test]
fn the_column_balances_every_component() {
    let p = rigorous::simulate(&bt(), &setup()).unwrap();
    for i in 0..2 {
        close(p.d[i] + p.b[i], 50.0, 1e-6);
    }
    close(p.d.iter().sum::<f64>(), 50.0, 1e-9);
    close(p.b.iter().sum::<f64>(), 50.0, 1e-9);
}

#[test]
fn temperatures_rise_down_the_column_and_benzene_goes_up() {
    let p = rigorous::simulate(&bt(), &setup()).unwrap();
    for w in p.t.windows(2) {
        assert!(w[1] >= w[0] - 1e-9);
    }
    assert!(p.x[0][0] > 0.9, "{}", p.x[0][0]);
    assert!(p.x[13][0] < 0.1, "{}", p.x[13][0]);
}

#[test]
fn the_condenser_liquid_matches_the_vapour_from_stage_two() {
    let p = rigorous::simulate(&bt(), &setup()).unwrap();
    close(p.x[0][0], p.y[1][0], 1e-6);
    assert_eq!(p.v[0], 0.0);
    close(p.l[0], 100.0, 1e-12);
    close(p.v[1], 150.0, 1e-12);
    close(p.l[13], 50.0, 1e-12);
}

#[test]
fn stages_agree_with_mccabe_thiele_for_the_same_column() {
    use stillwright::mccabe::{self, Curve, Spec};
    let m = bt();
    let p = rigorous::simulate(&m, &setup()).unwrap();
    // step a McCabe design to the distillate the simulation reached; with 13 equilibrium
    // stages below the total condenser the counts should agree within one
    let xd = p.x[0][0];
    let xb = p.x[13][0];
    let spec = Spec {
        feed: 100.0,
        zf: 0.5,
        q: 1.0,
        xd,
        xb,
        reflux: 2.0,
        murphree: 1.0,
    };
    let d = mccabe::design(
        &Curve {
            mix: &m,
            p: 101.325,
        },
        &spec,
    )
    .unwrap();
    assert!((d.stages - 13.0).abs() < 1.0, "{}", d.stages);
}

#[test]
fn more_stages_sharpen_the_split() {
    let m = bt();
    let short = rigorous::simulate(
        &m,
        &Setup {
            stages: 8,
            feed_stage: 4,
            ..setup()
        },
    )
    .unwrap();
    let long = rigorous::simulate(&m, &setup()).unwrap();
    assert!(long.x[0][0] > short.x[0][0]);
}

#[test]
fn a_pressure_drop_warms_the_lower_stages() {
    let m = bt();
    let flat = rigorous::simulate(&m, &setup()).unwrap();
    let dropping = rigorous::simulate(
        &m,
        &Setup {
            p_drop: 0.7,
            ..setup()
        },
    )
    .unwrap();
    assert!(dropping.t[13] > flat.t[13]);
    close(dropping.p[13], 101.325 + 13.0 * 0.7, 1e-12);
}

#[test]
fn a_three_component_column_sends_the_middle_both_ways() {
    let m = Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap());
    let s = Setup {
        stages: 16,
        feed_stage: 8,
        z: vec![0.3, 0.4, 0.3],
        distillate: 45.0,
        reflux: 2.5,
        ..setup()
    };
    let p = rigorous::simulate(&m, &s).unwrap();
    assert!(p.d[0] > 29.0, "{:?}", p.d);
    assert!(p.b[2] > 29.0, "{:?}", p.b);
    for i in 0..3 {
        close(p.d[i] + p.b[i], 100.0 * s.z[i], 1e-6);
    }
}

#[test]
fn a_bad_setup_is_refused() {
    let m = bt();
    assert!(rigorous::simulate(
        &m,
        &Setup {
            stages: 2,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            feed_stage: 1,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            feed_stage: 14,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            distillate: 120.0,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            z: vec![1.0],
            ..setup()
        }
    )
    .is_err());
    let starved = Setup {
        q: -2.0,
        reflux: 0.3,
        ..setup()
    };
    assert!(rigorous::simulate(&m, &starved).is_err());
}

#[test]
fn energy_balanced_flows_close_the_column_energy() {
    use stillwright::thermo;
    let m = bt();
    let s = setup();
    let p = rigorous::simulate_energy(&m, &s).unwrap();
    // the distillate and bottoms leave as saturated liquids
    let hf = thermo::liquid(&m, &s.z, m.bubble_t(&s.z, 101.325).unwrap().t);
    let hd = thermo::liquid(&m, &p.x[0], p.t[0]);
    let hb = thermo::liquid(&m, &p.x[13], p.t[13]);
    let into = 100.0 * hf / 3600.0 + p.reboiler;
    let out = 50.0 * hd / 3600.0 + 50.0 * hb / 3600.0 + p.condenser;
    close(into, out, 1e-6);
    for i in 0..2 {
        close(p.d[i] + p.b[i], 50.0, 1e-6);
    }
}

#[test]
fn toluenes_larger_heat_of_vaporisation_thins_the_vapour_toward_the_bottom() {
    let m = bt();
    let p = rigorous::simulate_energy(&m, &setup()).unwrap();
    // under constant molar overflow both sections carry 150 kmol/h of vapour; with energy
    // balances the toluene rich bottom stages carry less, as heats of vaporisation demand
    close(p.v[1], 150.0, 1e-9);
    assert!(p.v[13] < p.v[7], "{:?}", p.v);
    assert!(p.v[13] < 150.0 && p.v[13] > 120.0, "{}", p.v[13]);
    close(p.l[13], 50.0, 1e-12);
    // and the liquid follows the vapour by the total balance
    close(p.l[12] - p.v[13], 50.0, 1e-9);
}

#[test]
fn the_energy_simulation_lands_near_the_constant_overflow_one() {
    let m = bt();
    let a = rigorous::simulate(&m, &setup()).unwrap();
    let b = rigorous::simulate_energy(&m, &setup()).unwrap();
    assert!(
        (a.x[0][0] - b.x[0][0]).abs() < 0.02,
        "{} {}",
        a.x[0][0],
        b.x[0][0]
    );
    // the duties of the constant overflow run use its own flows
    assert!((a.condenser - b.condenser).abs() / b.condenser < 0.05);
}

#[test]
fn a_subcooled_feed_raises_the_reboiler_duty() {
    let m = bt();
    let warm = rigorous::simulate_energy(&m, &setup()).unwrap();
    let cold = rigorous::simulate_energy(&m, &Setup { q: 1.15, ..setup() }).unwrap();
    assert!(cold.reboiler > warm.reboiler);
}

#[test]
fn meeting_the_recoveries_moves_the_reflux_and_distillate() {
    use stillwright::rigorous::Targets;
    let m = bt();
    let t = Targets {
        light: 0,
        heavy: 1,
        light_recovery: 0.97,
        heavy_recovery: 0.96,
    };
    let (s, p) = rigorous::meet(&m, &setup(), &t).unwrap();
    let (a, b) = rigorous::recoveries(&p, &s, &t);
    close(a, 0.97, 1e-4);
    close(b, 0.96, 1e-4);
    // benzene's recovery and toluene's together fix the distillate by balance
    close(s.distillate, 0.97 * 50.0 + 0.04 * 50.0, 1e-3);
    assert!(s.reflux > 0.5 && s.reflux < 5.0, "{}", s.reflux);
}

#[test]
fn tighter_recoveries_need_more_reflux() {
    use stillwright::rigorous::Targets;
    let m = bt();
    let loose = Targets {
        light: 0,
        heavy: 1,
        light_recovery: 0.95,
        heavy_recovery: 0.95,
    };
    let tight = Targets {
        light_recovery: 0.985,
        heavy_recovery: 0.985,
        ..loose
    };
    let (a, _) = rigorous::meet(&m, &setup(), &loose).unwrap();
    let (b, _) = rigorous::meet(&m, &setup(), &tight).unwrap();
    assert!(b.reflux > a.reflux, "{} {}", a.reflux, b.reflux);
}

#[test]
fn recoveries_beyond_the_stages_are_refused() {
    use stillwright::rigorous::Targets;
    let m = bt();
    let t = Targets {
        light: 0,
        heavy: 1,
        light_recovery: 0.99999,
        heavy_recovery: 0.99999,
    };
    let short = Setup {
        stages: 6,
        feed_stage: 3,
        ..setup()
    };
    assert!(rigorous::meet(&m, &short, &t).is_err());
}

#[test]
fn a_murphree_efficiency_blunts_the_split() {
    let m = bt();
    let ideal = rigorous::simulate_energy(&m, &setup()).unwrap();
    let real = rigorous::simulate_energy(
        &m,
        &Setup {
            murphree: 0.6,
            ..setup()
        },
    )
    .unwrap();
    assert!(
        real.x[0][0] < ideal.x[0][0],
        "{} {}",
        real.x[0][0],
        ideal.x[0][0]
    );
    for i in 0..2 {
        close(real.d[i] + real.b[i], 50.0, 1e-6);
    }
    // the trays now fall short of equilibrium: the vapour off a tray is leaner than K x
    let j = 5;
    let k = m.k_values(&real.x[j], real.t[j], real.p[j]);
    assert!(real.y[j][0] < k[0] * real.x[j][0]);
    assert!(rigorous::simulate(
        &m,
        &Setup {
            murphree: 1.5,
            ..setup()
        }
    )
    .is_err());
}

#[test]
fn a_side_stream_balances_and_comes_off_its_stage() {
    use stillwright::rigorous::SideDraw;
    let m = Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap());
    let s = Setup {
        stages: 20,
        feed_stage: 10,
        z: vec![0.3, 0.4, 0.3],
        distillate: 30.0,
        reflux: 3.0,
        side: Some(SideDraw {
            stage: 6,
            flow: 25.0,
        }),
        ..setup()
    };
    let p = rigorous::simulate_energy(&m, &s).unwrap();
    for i in 0..3 {
        close(p.d[i] + p.side[i] + p.b[i], 100.0 * s.z[i], 1e-6);
    }
    close(p.side.iter().sum::<f64>(), 25.0, 1e-9);
    close(p.side[1] / 25.0, p.x[5][1], 1e-9);
    // a hexane rich cut between the light top and the heavy bottom
    assert!(p.side[1] / 25.0 > 0.4, "{:?}", p.side);
    close(p.l[19], 100.0 - 30.0 - 25.0, 1e-9);
    let cmo = rigorous::simulate(&m, &s).unwrap();
    close(cmo.l[5], 3.0 * 30.0 - 25.0, 1e-9);
}

#[test]
fn a_misplaced_side_stream_is_refused() {
    use stillwright::rigorous::SideDraw;
    let m = bt();
    let at_top = Setup {
        side: Some(SideDraw {
            stage: 1,
            flow: 5.0,
        }),
        ..setup()
    };
    assert!(rigorous::simulate(&m, &at_top).is_err());
    let too_much = Setup {
        side: Some(SideDraw {
            stage: 5,
            flow: 60.0,
        }),
        ..setup()
    };
    assert!(rigorous::simulate(&m, &too_much).is_err());
}
