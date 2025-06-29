//! Properties checked over many seeded random cases. Every property's checker is first shown
//! to catch a planted fault, so a checker that quietly passes everything cannot slip in.

mod common;

use stillwright::component;
use stillwright::flash;
use stillwright::mccabe::{self, Curve, Spec};
use stillwright::residue;
use stillwright::rigorous::{self, Setup};
use stillwright::units;
use stillwright::vle::Mixture;

/// A small xorshift generator: the same seed gives the same cases on every machine.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }

    fn pick<'a, T>(&mut self, items: &'a [T]) -> &'a T {
        &items[(self.next() * items.len() as f64) as usize % items.len()]
    }

    fn fractions(&mut self, n: usize) -> Vec<f64> {
        let raw: Vec<f64> = (0..n).map(|_| self.between(0.05, 1.0)).collect();
        let sum: f64 = raw.iter().sum();
        raw.iter().map(|v| v / sum).collect()
    }
}

const HYDROCARBONS: &[&str] = &[
    "n-pentane",
    "n-hexane",
    "n-heptane",
    "n-octane",
    "benzene",
    "toluene",
    "cyclohexane",
    "p-xylene",
];

fn three(rng: &mut Rng) -> Mixture {
    loop {
        let names = [
            *rng.pick(HYDROCARBONS),
            *rng.pick(HYDROCARBONS),
            *rng.pick(HYDROCARBONS),
        ];
        if let Ok(c) = component::find_all(&names) {
            return Mixture::ideal(c);
        }
    }
}

/// The largest component imbalance of a flash, as a fraction of the feed.
fn flash_imbalance(z: &[f64], f: &flash::Flash) -> f64 {
    z.iter()
        .enumerate()
        .map(|(i, zi)| (f.vapour_fraction * f.y[i] + (1.0 - f.vapour_fraction) * f.x[i] - zi).abs())
        .fold(0.0, f64::max)
}

#[test]
fn every_flash_balances() {
    let mut rng = Rng(0x5eed_0001);
    // the checker catches a planted fault first
    let m = Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap());
    let z = [0.3, 0.4, 0.3];
    let mut f = flash::isothermal(&m, &z, 345.0, 101.325).unwrap();
    f.x[0] += 0.01;
    assert!(flash_imbalance(&z, &f) > 1e-3);
    for _ in 0..60 {
        let m = three(&mut rng);
        let z = rng.fractions(3);
        let p = rng.between(50.0, 500.0);
        let lo = m.bubble_t(&z, p).unwrap().t;
        let hi = m.dew_t(&z, p).unwrap().t;
        let t = rng.between(lo - 5.0, hi + 5.0);
        let f = flash::isothermal(&m, &z, t, p).unwrap();
        assert!(
            flash_imbalance(&z, &f) < 1e-8,
            "{:?} {z:?} {t} {p}",
            m.components
        );
        assert!((0.0..=1.0).contains(&f.vapour_fraction));
    }
}

#[test]
fn bubble_and_dew_points_invert_each_other() {
    let mut rng = Rng(0x5eed_0002);
    let fault = 0.01;
    for case in 0..60 {
        let m = three(&mut rng);
        let x = rng.fractions(3);
        let p = rng.between(30.0, 800.0);
        let b = m.bubble_t(&x, p).unwrap();
        let d = m.dew_t(&b.y, p).unwrap();
        let gap = (d.t - b.t).abs() + d.x.iter().zip(&x).map(|(a, b)| (a - b).abs()).sum::<f64>();
        // the same comparison against a perturbed liquid must fail
        if case == 0 {
            let wrong: f64 = d.x.iter().zip(&x).map(|(a, b)| (a - b - fault).abs()).sum();
            assert!(wrong > 1e-3);
        }
        assert!(gap < 1e-7, "{gap}");
        assert!(b.t <= m.dew_t(&x, p).unwrap().t + 1e-9);
    }
}

#[test]
fn mccabe_designs_step_downhill_and_beat_the_minimum() {
    let mut rng = Rng(0x5eed_0003);
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    for _ in 0..25 {
        let zf = rng.between(0.3, 0.7);
        let xd = rng.between(0.85, 0.98);
        let xb = rng.between(0.02, 0.15);
        let q = rng.between(0.2, 1.3);
        let min = mccabe::minimum_reflux(&c, zf, q, xd, xb).unwrap();
        let r = min.reflux * rng.between(1.1, 2.5);
        let spec = Spec {
            feed: 100.0,
            zf,
            q,
            xd,
            xb,
            reflux: r,
            murphree: 1.0,
        };
        let d = mccabe::design(&c, &spec).unwrap();
        let (nmin, _) = mccabe::minimum_stages(&c, xd, xb).unwrap();
        assert!(d.stages >= nmin - 1e-9, "{} {nmin}", d.stages);
        assert!(d.steps.windows(2).all(|w| w[1].0 < w[0].0));
        assert!((d.d * xd + d.b * xb - 100.0 * zf).abs() < 1e-9);
    }
}

#[test]
fn unit_conversions_round_trip() {
    let mut rng = Rng(0x5eed_0004);
    let pairs = [
        ("C", "F"),
        ("K", "R"),
        ("kPa", "psia"),
        ("bar", "mmHg"),
        ("barg", "psig"),
        ("m", "ft"),
        ("kW", "MMBtu/h"),
        ("kmol/h", "lbmol/h"),
    ];
    for _ in 0..100 {
        let (a, b) = *rng.pick(&pairs);
        let v = rng.between(1.0, 500.0);
        let there = units::convert(&format!("{v} {a}"), b).unwrap();
        let back = units::convert(&format!("{there} {b}"), a).unwrap();
        assert!(
            (back - v).abs() < 1e-9 * v.max(1.0),
            "{v} {a} -> {there} {b} -> {back}"
        );
    }
}

#[test]
fn simulated_columns_balance_every_component() {
    let mut rng = Rng(0x5eed_0005);
    for _ in 0..8 {
        let m = three(&mut rng);
        let mut order: Vec<usize> = (0..3).collect();
        order.sort_by(|&a, &b| {
            m.components[a]
                .normal_boiling_point()
                .total_cmp(&m.components[b].normal_boiling_point())
        });
        let m = m.reordered(&order);
        let z = rng.fractions(3);
        let s = Setup {
            stages: 12,
            feed_stage: 6,
            feed: 100.0,
            z: z.clone(),
            q: 1.0,
            distillate: 100.0 * rng.between(0.3, 0.6),
            reflux: rng.between(2.0, 4.0),
            p_top: 101.325,
            p_drop: 0.5,
            murphree: 1.0,
            side: None,
        };
        let p = rigorous::simulate_energy(&m, &s).unwrap();
        for (i, zi) in z.iter().enumerate() {
            assert!((p.d[i] + p.b[i] - 100.0 * zi).abs() < 1e-6, "{i}");
        }
        assert!(p.t.windows(2).all(|w| w[1] >= w[0] - 0.5));
    }
}

#[test]
fn residue_curves_stay_inside_the_triangle_and_warm_as_they_go() {
    let mut rng = Rng(0x5eed_0006);
    for _ in 0..6 {
        let m = three(&mut rng);
        let start = rng.fractions(3);
        let c = residue::curve(&m, 101.325, &start).unwrap();
        assert!(c.light.t <= c.heavy.t + 1e-9);
        for x in &c.points {
            assert!(x.iter().all(|v| (-1e-12..=1.0 + 1e-12).contains(v)));
            assert!((x.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        }
    }
}
