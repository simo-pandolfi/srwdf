// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `circuits::ToneStack` against two independent models: the transfer
//! function published by Yeh & Smith (DAFx-06) and a nodal analysis of the
//! schematic, both discretised with the bilinear transform. Run with
//! `--nocapture` to see the measured errors.

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

mod common;

use common::{Cx, GND, Nodal, VIN, bilinear_s, dft, max_abs_err, test_signal, z_at};
use srwdf::adaptors::rtype::Scatter;
use srwdf::circuit::Circuit;
use srwdf::circuits::tone_stack::{
    BridgeScatter, C1, C2, C3, MIN_FRACTION, R1, R2, R3, R4, ToneStack, bass_taper,
};

const FS: f64 = 44_100.0;
const FREQS: [f64; 6] = [20.0, 100.0, 440.0, 1_000.0, 5_000.0, 15_000.0];

/// Track fractions `(l, m, t)` of the control positions.
fn fractions(bass: f64, mid: f64, treble: f64) -> (f64, f64, f64) {
    let limit = |v: f64| v.clamp(MIN_FRACTION, 1.0 - MIN_FRACTION);
    (limit(bass_taper(bass)), limit(mid), limit(treble))
}

/// Coefficients `(b1, b2, b3, a1, a2, a3)` of equation (1) of the paper
/// (`a0` = 1), for the track fractions `l`, `m`, `t`.
fn paper_coefficients(l: f64, m: f64, t: f64) -> (f64, f64, f64, f64, f64, f64) {
    let c123 = C1 * C2 * C3;
    let b1 = t * C1 * R1 + m * C3 * R3 + l * (C1 * R2 + C2 * R2) + (C1 * R3 + C2 * R3);
    let b2 = t * (C1 * C2 * R1 * R4 + C1 * C3 * R1 * R4)
        - m * m * (C1 * C3 * R3 * R3 + C2 * C3 * R3 * R3)
        + m * (C1 * C3 * R1 * R3 + C1 * C3 * R3 * R3 + C2 * C3 * R3 * R3)
        + l * (C1 * C2 * R1 * R2 + C1 * C2 * R2 * R4 + C1 * C3 * R2 * R4)
        + l * m * (C1 * C3 * R2 * R3 + C2 * C3 * R2 * R3)
        + (C1 * C2 * R1 * R3 + C1 * C2 * R3 * R4 + C1 * C3 * R3 * R4);
    let b3 = c123
        * (l * m * (R1 * R2 * R3 + R2 * R3 * R4) - m * m * (R1 * R3 * R3 + R3 * R3 * R4)
            + m * (R1 * R3 * R3 + R3 * R3 * R4)
            + t * R1 * R3 * R4
            - t * m * R1 * R3 * R4
            + t * l * R1 * R2 * R4);
    let a1 =
        (C1 * R1 + C1 * R3 + C2 * R3 + C2 * R4 + C3 * R4) + m * C3 * R3 + l * (C1 * R2 + C2 * R2);
    let a2 = m * (C1 * C3 * R1 * R3 - C2 * C3 * R3 * R4 + C1 * C3 * R3 * R3 + C2 * C3 * R3 * R3)
        + l * m * (C1 * C3 * R2 * R3 + C2 * C3 * R2 * R3)
        - m * m * (C1 * C3 * R3 * R3 + C2 * C3 * R3 * R3)
        + l * (C1 * C2 * R2 * R4 + C1 * C2 * R1 * R2 + C1 * C3 * R2 * R4 + C2 * C3 * R2 * R4)
        + (C1 * C2 * R1 * R4
            + C1 * C3 * R1 * R4
            + C1 * C2 * R3 * R4
            + C1 * C2 * R1 * R3
            + C1 * C3 * R3 * R4
            + C2 * C3 * R3 * R4);
    let a3 = c123
        * (l * m * (R1 * R2 * R3 + R2 * R3 * R4) - m * m * (R1 * R3 * R3 + R3 * R3 * R4)
            + m * (R3 * R3 * R4 + R1 * R3 * R3 - R1 * R3 * R4)
            + l * R1 * R2 * R4
            + R1 * R3 * R4);
    (b1, b2, b3, a1, a2, a3)
}

/// `x` through equation (2) of the paper (bilinear transform of equation
/// (1) with `c = 2·fs`), as a direct-form difference equation.
fn paper_filter(l: f64, m: f64, t: f64, fs: f64, x: &[f64]) -> Vec<f64> {
    let (b1, b2, b3, a1, a2, a3) = paper_coefficients(l, m, t);
    let c = 2.0 * fs;
    let (b1, b2, b3) = (b1 * c, b2 * c * c, b3 * c * c * c);
    let (a1, a2, a3) = (a1 * c, a2 * c * c, a3 * c * c * c);
    let b = [
        -b1 - b2 - b3,
        -b1 + b2 + 3.0 * b3,
        b1 + b2 - 3.0 * b3,
        b1 - b2 + b3,
    ];
    let a = [
        -1.0 - a1 - a2 - a3,
        -3.0 - a1 + a2 + 3.0 * a3,
        -3.0 + a1 + a2 - 3.0 * a3,
        -1.0 + a1 - a2 + a3,
    ];
    let (mut xs, mut ys) = ([0.0; 3], [0.0; 3]);
    x.iter()
        .map(|&x0| {
            let y0 = (b[0] * x0 + b[1] * xs[0] + b[2] * xs[1] + b[3] * xs[2]
                - a[1] * ys[0]
                - a[2] * ys[1]
                - a[3] * ys[2])
                / a[0];
            xs = [x0, xs[0], xs[1]];
            ys = [y0, ys[0], ys[1]];
            y0
        })
        .collect()
}

/// `Vo` for `Vi` = 1 by nodal analysis, one node per junction of the
/// schematic: C1/(1−t)R1 0, Vo 1, b 2, n 3, l·R2/(1−m)R3 4, x 5.
fn nodal(s: Cx, l: f64, m: f64, t: f64) -> Cx {
    let g = |r: f64| Cx::real(1.0 / r);
    let y = |c: f64| s * Cx::real(c);
    let mut n = Nodal::new(6);
    n.branch(VIN, 0, y(C1))
        .branch(0, 1, g((1.0 - t) * R1))
        .branch(1, 2, g(t * R1))
        .branch(VIN, 3, g(R4))
        .branch(3, 2, y(C2))
        .branch(3, 5, y(C3))
        .branch(2, 4, g(l * R2))
        .branch(4, 5, g((1.0 - m) * R3))
        .branch(5, GND, g(m * R3));
    n.solve()[1]
}

/// Sample by sample against equation (2), for 0, 0.5 and 1 of every control
/// and two intermediate settings.
#[test]
fn matches_published_transfer_function() {
    let x = test_signal(44_100);
    let mut settings = vec![(0.3, 0.6, 0.7), (0.8, 0.2, 0.35)];
    for bass in [0.0, 0.5, 1.0] {
        for mid in [0.0, 0.5, 1.0] {
            for treble in [0.0, 0.5, 1.0] {
                settings.push((bass, mid, treble));
            }
        }
    }
    let mut worst = 0.0_f64;
    for (bass, mid, treble) in settings {
        let y = ToneStack::new(FS, bass, mid, treble).process_signal(&x);
        let (l, m, t) = fractions(bass, mid, treble);
        let err = max_abs_err(&y, &paper_filter(l, m, t, FS, &x));
        assert!(
            err < 1e-10,
            "bass {bass} mid {mid} treble {treble}: {err:e}"
        );
        worst = worst.max(err);
    }
    println!("tone_stack vs Yeh & Smith eq. (2): max err {worst:.3e}");
}

/// Frequency response against the nodal analysis.
#[test]
fn matches_nodal_analysis() {
    let mut worst = 0.0_f64;
    for (bass, mid, treble) in [(0.5, 0.5, 0.5), (0.1, 0.9, 0.25), (0.9, 0.1, 0.75)] {
        let ir = ToneStack::new(FS, bass, mid, treble).get_impulse_response(2 * 44_100, 1.0);
        let (l, m, t) = fractions(bass, mid, treble);
        for f in FREQS {
            let model = nodal(bilinear_s(z_at(f, FS, 1.0), FS), l, m, t);
            worst = worst.max((dft(&ir, f, FS) - model).abs());
        }
    }
    println!("tone_stack vs nodal analysis: max err {worst:.3e}");
    assert!(worst < 1e-11, "{worst:e}");
}

/// Controls changed one at a time give the output of a circuit built with
/// the final values, from rest; the sample rate too.
#[test]
fn setters_match_constructor() {
    let x = test_signal(2_000);
    let mut changed = ToneStack::new(FS, 0.5, 0.5, 0.5);
    let _ = changed.process_signal(&x);
    changed.set_bass(0.2);
    changed.set_mid(0.8);
    changed.set_treble(0.9);
    let mut direct = ToneStack::new(FS, 0.2, 0.8, 0.9);
    assert_eq!(changed.process_signal(&x), direct.process_signal(&x));

    changed.set_sample_rate(96_000.0);
    assert_eq!(changed.sample_rate(), 96_000.0);
    let mut direct = ToneStack::new(96_000.0, 0.2, 0.8, 0.9);
    assert_eq!(changed.process_signal(&x), direct.process_signal(&x));
}

/// Positions outside 0 to 1 are clamped.
#[test]
fn controls_are_clamped() {
    let mut a = ToneStack::new(FS, -1.0, 2.0, -0.5);
    assert_eq!((a.bass(), a.mid(), a.treble()), (0.0, 1.0, 0.0));
    a.set_bass(3.0);
    a.set_mid(-3.0);
    a.set_treble(1.5);
    assert_eq!((a.bass(), a.mid(), a.treble()), (1.0, 0.0, 1.0));
    let mut b = ToneStack::new(FS, 1.0, 0.0, 1.0);
    let x = test_signal(500);
    assert_eq!(a.process_signal(&x), b.process_signal(&x));
}

/// Properties of a lossless reciprocal junction: `S·S = I`, and
/// `Σ_k g_k·b_k² = Σ_k g_k·a_k²` (that is `Sᵀ·G·S = G`).
#[test]
fn bridge_is_lossless() {
    let mut rp = [f64::NAN, 3.3e3, 56e3, 470.0, 12e3, 220e3];
    let mut s = [[0.0; 6]; 6];
    rp[0] = BridgeScatter.scatter(&rp, &mut s);
    assert_eq!(s[0][0], 0.0);
    for i in 0..6 {
        for j in 0..6 {
            let ss: f64 = (0..6).map(|k| s[i][k] * s[k][j]).sum();
            let sgs: f64 = (0..6).map(|k| s[k][i] * s[k][j] / rp[k]).sum();
            let (id, g) = if i == j {
                (1.0, 1.0 / rp[i])
            } else {
                (0.0, 0.0)
            };
            assert!((ss - id).abs() < 1e-11, "S·S [{i}][{j}] = {ss}");
            let scale = 1.0 / (rp[i] * rp[j]).sqrt();
            assert!((sgs - g).abs() < 1e-12 * scale, "SᵀGS [{i}][{j}]");
        }
    }
}
