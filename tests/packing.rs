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
fn a_sized_bed_runs_at_its_design_fraction() {
    let l = water_like();
    let p = packing::find("pall 38").unwrap();
    let s = packing::size(&l, &p, 0.7).unwrap();
    close(packing::percent_flood(&l, &p, s.diameter), 0.7, 1e-9);
    close(s.area * 0.7 * s.u_flood, l.vapour_volume(), 1e-9);
    assert!(packing::size(&l, &p, 1.0).is_err());
}
