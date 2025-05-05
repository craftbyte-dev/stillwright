mod common;

use common::close;
use stillwright::packing::{self, Kind, CATALOGUE};
use stillwright::props::Phases;
use stillwright::trays::Load;

fn water_like() -> Load {
    // an aqueous section at one atmosphere: water liquid, light vapour
    Load {
        vapour: 200.0,
        liquid: 200.0,
        props: Phases {
            rho_l: 958.0,
            rho_v: 0.6,
            m_l: 18.0,
            m_v: 18.0,
            mu_l: 0.28,
            sigma: 59.0,
        },
    }
}

#[test]
fn the_catalogue_is_sane() {
    assert!(CATALOGUE.len() >= 12);
    for p in CATALOGUE {
        assert!(p.fp > 30.0 && p.fp < 600.0, "{}", p.name);
        assert!(p.area > 50.0, "{}", p.name);
    }
    // bigger rings of one family have a smaller packing factor
    let a = packing::find("pall 25").unwrap();
    let b = packing::find("pall 50").unwrap();
    assert!(b.fp < a.fp);
    assert_eq!(
        packing::find("structured 250 45").unwrap().kind,
        Kind::Structured
    );
}

#[test]
fn finding_by_fragments_refuses_ambiguity() {
    assert_eq!(
        packing::find("raschig 25mm").unwrap().name,
        "ceramic raschig rings 25 mm"
    );
    let e = packing::find("pall").unwrap_err();
    assert!(e.to_string().contains("matches 4 packings"), "{e}");
    assert!(packing::find("tellerettes").is_err());
}

#[test]
fn the_flooding_curve_falls_with_the_flow_parameter() {
    let a = packing::flood_ordinate(0.01);
    let b = packing::flood_ordinate(0.1);
    let c = packing::flood_ordinate(1.0);
    assert!(a > b && b > c);
    // at X = 1 the fit reads exp(-3.7121)
    close(c, (-3.7121f64).exp(), 1e-12);
    // and the chart's flooding line reads 0.2 to 0.3 at X = 0.01
    assert!(a > 0.15 && a < 0.3, "{a}");
}

#[test]
fn water_floods_a_25_mm_ring_bed_at_a_few_metres_a_second() {
    let l = water_like();
    let u = packing::flood_velocity(&l, &packing::find("pall 25").unwrap());
    assert!(u > 1.5 && u < 5.0, "{u}");
    let raschig = packing::flood_velocity(&l, &packing::find("raschig 25").unwrap());
    assert!(raschig < u);
}

#[test]
fn a_light_vapour_floods_by_pressure_drop_before_the_eckert_curve() {
    let l = water_like();
    let p = packing::find("pall 38").unwrap();
    let eckert = packing::eckert_velocity(&l, &p);
    let by_drop = packing::pressure_drop_velocity(&l, &p);
    assert!(by_drop < eckert, "{by_drop} {eckert}");
    assert_eq!(packing::flood_velocity(&l, &p), by_drop);
    // at that velocity the bed loses exactly the flood pressure drop
    let s = packing::size(&l, &p, 0.5).unwrap();
    let flooded = s.diameter * 0.5f64.sqrt();
    let dp = packing::pressure_drop(&l, &p, flooded);
    close(dp, packing::flood_pressure_drop(&p), 1e-6);
}

#[test]
fn a_sized_bed_runs_at_its_design_fraction() {
    let l = water_like();
    let p = packing::find("pall 38").unwrap();
    let s = packing::size(&l, &p, 0.7).unwrap();
    close(packing::percent_flood(&l, &p, s.diameter), 0.7, 1e-9);
    close(s.area * 0.7 * s.u_flood, l.vapour_volume(), 1e-9);
    assert!(packing::size(&l, &p, 1.0).is_err());
}

#[test]
fn hetp_follows_the_rules_of_thumb() {
    close(
        packing::hetp(&packing::find("pall 25").unwrap()),
        0.45,
        1e-12,
    );
    close(
        packing::hetp(&packing::find("pall 50").unwrap()),
        0.9,
        1e-12,
    );
    close(packing::hetp(&packing::find("250 45").unwrap()), 0.5, 1e-12);
    close(packing::hetp(&packing::find("500 45").unwrap()), 0.3, 1e-12);
    // a steeper corrugation trades efficiency for capacity
    let steep = packing::find("250 60").unwrap();
    assert!(packing::hetp(&steep) > 0.5);
}

#[test]
fn kister_and_gill_put_a_38_mm_ring_bed_near_a_kilopascal_a_metre_at_flood() {
    let p = packing::find("pall 38").unwrap();
    let want = 0.12 * 28f64.powf(0.7) * 249.089 / 0.3048;
    close(packing::flood_pressure_drop(&p), want, 1e-9);
    assert!(want > 900.0 && want < 1100.0, "{want}");
}

#[test]
fn robbins_pressure_drop_rises_with_the_vapour_and_toward_flood() {
    let l = water_like();
    let p = packing::find("pall 38").unwrap();
    let s = packing::size(&l, &p, 0.7).unwrap();
    let at = packing::pressure_drop(&l, &p, s.diameter);
    // an ordinary operating bed loses 100 to 600 Pa/m
    assert!(at > 80.0 && at < 700.0, "{at}");
    let tight = packing::pressure_drop(&l, &p, s.diameter * 0.9);
    assert!(tight > at);
    assert!(at < packing::flood_pressure_drop(&p));
}

#[test]
fn beds_split_at_the_feed_and_at_the_height_limit() {
    let p = packing::find("pall 50").unwrap();
    let b = packing::beds(&p, 21.0, 9);
    close(b.rectifying, 8.0 * 0.9, 1e-12);
    close(b.stripping, 12.0 * 0.9, 1e-12);
    assert_eq!(b.rectifying_beds, 2);
    assert_eq!(b.stripping_beds, 2);
    close(b.total(), 20.0 * 0.9, 1e-12);
    let short = packing::beds(&p, 3.0, 1);
    assert_eq!(short.rectifying_beds, 1);
    assert_eq!(short.rectifying, 0.0);
}
