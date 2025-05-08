mod common;

use common::close;
use stillwright::numeric::{bracket, brent, normalise};

#[test]
fn brent_finds_a_cube_root() {
    let r = brent("cube root", |x| x * x * x - 10.0, 0.0, 5.0, 1e-12).unwrap();
    close(r, 10f64.cbrt(), 1e-11);
}

#[test]
fn brent_refuses_ends_that_do_not_bracket() {
    let e = brent("square", |x| x * x + 1.0, -1.0, 1.0, 1e-9).unwrap_err();
    assert!(e.to_string().contains("no root"), "{e}");
}

#[test]
fn brent_returns_an_exact_end() {
    assert_eq!(brent("line", |x| x - 2.0, 2.0, 5.0, 1e-9).unwrap(), 2.0);
    assert_eq!(brent("line", |x| x - 5.0, 2.0, 5.0, 1e-9).unwrap(), 5.0);
}

#[test]
fn brent_handles_a_flat_then_steep_function() {
    let r = brent("exp", |x: f64| x.exp() - 1e6, 0.0, 30.0, 1e-12).unwrap();
    close(r, 1e6f64.ln(), 1e-12);
}

#[test]
fn bracket_widens_until_the_sign_changes() {
    let (a, b) = bracket(|x| x - 37.0, 0.0, 1.0, 20).unwrap();
    assert!(a <= 37.0 && b >= 37.0);
    assert!(bracket(|x| x * x + 1.0, 0.0, 1.0, 10).is_none());
}

#[test]
fn normalise_scales_and_refuses() {
    assert_eq!(normalise(&[1.0, 3.0]).unwrap(), vec![0.25, 0.75]);
    assert!(normalise(&[0.0, 0.0]).is_err());
    assert!(normalise(&[1.0, -0.5]).is_err());
    assert!(normalise(&[1.0, f64::NAN]).is_err());
}

#[test]
fn thomas_solves_a_small_system() {
    use stillwright::numeric::thomas;
    // 2x - y = 1, -x + 2y - z = 0, -y + 2z = 1 has x = y = z = 1
    let x = thomas(
        &[0.0, -1.0, -1.0],
        &[2.0, 2.0, 2.0],
        &[-1.0, -1.0, 0.0],
        &[1.0, 0.0, 1.0],
    )
    .unwrap();
    for v in x {
        close(v, 1.0, 1e-12);
    }
    assert!(thomas(&[0.0], &[0.0], &[0.0], &[1.0]).is_none());
    assert!(thomas(&[0.0, 1.0], &[1.0], &[0.0], &[1.0]).is_none());
    assert_eq!(thomas(&[0.0], &[4.0], &[0.0], &[2.0]).unwrap(), vec![0.5]);
}
