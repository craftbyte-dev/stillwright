mod common;

use common::close;
use stillwright::component;
use stillwright::props;
use stillwright::vle::Mixture;

fn find(name: &str) -> component::Component {
    component::find(name).unwrap()
}

#[test]
fn properties_at_the_reference_temperature_are_the_library_values() {
    let w = find("water");
    close(props::component_density(&w, 293.15), 998.0, 1e-12);
    close(props::component_viscosity(&w, 298.15), 0.890, 1e-12);
    close(props::component_surface_tension(&w, 293.15), 72.8, 1e-12);
}

#[test]
fn water_at_its_boiling_point_matches_the_steam_tables_roughly() {
    let w = find("water");
    // 958 kg/m3, 0.282 mPa s and 58.9 mN/m at 100 C
    // Rackett is at its weakest on water, a few percent low; good enough for flooding,
    // which goes as the square root of the density
    let rho = props::component_density(&w, 373.15);
    assert!((rho - 958.0).abs() / 958.0 < 0.05, "{rho}");
    let mu = props::component_viscosity(&w, 373.15);
    assert!((mu - 0.282).abs() < 0.05, "{mu}");
    // the generic exponent runs about a tenth low on water; flooding takes it to the
    // fifth power, so that is two percent on a velocity
    let sigma = props::component_surface_tension(&w, 373.15);
    assert!((sigma - 58.9).abs() / 58.9 < 0.12, "{sigma}");
}

#[test]
fn toluene_at_its_boiling_point() {
    let t = find("toluene");
    // about 780 kg/m3, 0.25 mPa s and 18 mN/m at 110.6 C
    let tb = t.normal_boiling_point();
    let rho = props::component_density(&t, tb);
    assert!((rho - 780.0).abs() < 15.0, "{rho}");
    // the Lewis and Squires chart is good to about a fifth
    let mu = props::component_viscosity(&t, tb);
    assert!((mu - 0.25).abs() / 0.25 < 0.22, "{mu}");
    let sigma = props::component_surface_tension(&t, tb);
    assert!((sigma - 18.0).abs() < 2.0, "{sigma}");
}

#[test]
fn every_property_falls_as_the_liquid_warms() {
    for c in component::library() {
        let lo = c.normal_boiling_point() - 30.0;
        let hi = c.normal_boiling_point() + 10.0;
        assert!(
            props::component_density(&c, hi) < props::component_density(&c, lo),
            "{}",
            c.name
        );
        assert!(
            props::component_viscosity(&c, hi) < props::component_viscosity(&c, lo),
            "{}",
            c.name
        );
        assert!(
            props::component_surface_tension(&c, hi) < props::component_surface_tension(&c, lo),
            "{}",
            c.name
        );
    }
}

#[test]
fn surface_tension_vanishes_at_the_critical_point() {
    let c = find("propane");
    assert_eq!(props::component_surface_tension(&c, c.tc), 0.0);
    assert_eq!(props::component_surface_tension(&c, c.tc + 10.0), 0.0);
}

#[test]
fn mixtures_lie_between_their_components() {
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let t = 365.0;
    let x = [0.5, 0.5];
    let rho = props::liquid_density(&m, &x, t);
    let a = props::component_density(&m.components[0], t);
    let b = props::component_density(&m.components[1], t);
    assert!(rho > a.min(b) && rho < a.max(b));
    let mu = props::liquid_viscosity(&m, &x, t);
    let ma = props::component_viscosity(&m.components[0], t);
    let mb = props::component_viscosity(&m.components[1], t);
    close(mu, (ma * mb).sqrt(), 1e-12);
    close(props::molar_mass(&m, &x), 0.5 * (78.114 + 92.141), 1e-12);
}

#[test]
fn vapour_density_follows_the_gas_law() {
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    // benzene vapour at its boiling point: 78.1 x 101.325 / (8.314 x 353.2) = 2.70 kg/m3
    let rho = props::vapour_density(&m, &[1.0, 0.0], 353.2, 101.325);
    close(rho, 2.695, 0.002);
    let p = props::phases(&m, &[0.5, 0.5], &[0.7, 0.3], 365.0, 101.325);
    assert!(p.rho_l / p.rho_v > 200.0);
    assert!(p.m_v < p.m_l);
}
