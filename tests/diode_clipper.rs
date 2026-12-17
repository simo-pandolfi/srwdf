// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `circuits::DiodeClipper` against an independent solution of the circuit
//! equation (trapezoidal rule, solved with Newton's method), its static
//! limit and its small-signal response. Run with `--nocapture` to see the
//! measured errors.
//!
//! The WDF capacitor is the trapezoidal rule, so with an exact Wright omega
//! function the two solutions would agree to rounding. The differences
//! measured here come from the approximation `omega4`; the tolerances are set
//! just above them.

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

mod common;

use std::f64::consts::PI;

use common::{Cx, bilinear_s, dft, max_abs_err, test_signal, z_at};
use srwdf::circuit::Circuit;
use srwdf::circuits::diode_clipper::{CAPACITANCE, DiodeClipper, DiodeModel, RESISTANCE};

/// Softer, higher-threshold diode, to exercise other parameters.
const OTHER: DiodeModel = DiodeModel {
    saturation_current: 1e-12,
    emission_voltage: 60e-3,
};

/// Solution `v` of `g·v + 2·Is·sinh(v/VT) = i` with Newton's method, from
/// `v`, with limited steps.
fn solve_node(g: f64, i: f64, d: DiodeModel, mut v: f64) -> f64 {
    let (is, vt) = (d.saturation_current, d.emission_voltage);
    for _ in 0..1_000 {
        let f = g * v + 2.0 * is * (v / vt).sinh() - i;
        let df = g + 2.0 * is / vt * (v / vt).cosh();
        let step = (f / df).clamp(-vt, vt);
        v -= step;
        if step.abs() < 1e-15 {
            return v;
        }
    }
    panic!("Newton's method did not converge");
}

/// The clipper by nodal analysis, with the trapezoidal companion model of
/// the capacitor.
fn newton_clipper(fs: f64, d: DiodeModel, x: &[f64]) -> Vec<f64> {
    let gc = 2.0 * CAPACITANCE * fs;
    let (mut v, mut ic) = (0.0, 0.0);
    x.iter()
        .map(|&vi| {
            let history = gc * v + ic;
            v = solve_node(1.0 / RESISTANCE + gc, vi / RESISTANCE + history, d, v);
            ic = gc * v - history;
            v
        })
        .collect()
}

/// 110 Hz and 165 Hz, 4.5 V peak: a test signal of the dissertation.
fn two_tones(fs: f64, n: usize) -> Vec<f64> {
    let tone = |k: usize, f: f64| (2.0 * PI * f * k as f64 / fs).sin();
    let x: Vec<f64> = (0..n).map(|k| tone(k, 110.0) + tone(k, 165.0)).collect();
    let peak = x.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    x.iter().map(|v| 4.5 / peak * v).collect()
}

#[test]
fn matches_newton_solution() {
    let mut worst = 0.0_f64;
    for fs in [48_000.0, 8.0 * 48_000.0] {
        let n = (0.05 * fs) as usize;
        let noise: Vec<f64> = test_signal(n).iter().map(|v| 10.0 * v).collect();
        for (name, x) in [("two tones", two_tones(fs, n)), ("test signal", noise)] {
            for d in [DiodeModel::N914, OTHER] {
                let y = DiodeClipper::new(fs, 0.0, d).process_signal(&x);
                let err = max_abs_err(&y, &newton_clipper(fs, d, &x));
                println!("diode_clipper vs Newton, fs {fs}, {name}, {d:?}: max err {err:.2e} V");
                worst = worst.max(err);
            }
        }
    }
    assert!(worst < 5e-3, "{worst:e}");
}

/// Constant input: `(Vi − Vo)/R = 2·Is·sinh(Vo/VT)`, odd in `Vi`.
#[test]
fn static_limit_matches_the_diode_law() {
    for vi in [0.1, 0.5, 1.0, 4.5, 20.0] {
        let expected = solve_node(1.0 / RESISTANCE, vi / RESISTANCE, DiodeModel::N914, 0.0);
        let settle = |v: f64| {
            let mut clipper = DiodeClipper::new(48_000.0, 0.0, DiodeModel::N914);
            clipper.process_signal(&vec![v; 4_800])[4_799]
        };
        let (pos, neg) = (settle(vi), settle(-vi));
        println!("diode_clipper, {vi} V dc: {pos:.5} V (diode law {expected:.5} V)");
        assert!((pos - expected).abs() < 5e-3, "{vi} V: {pos} vs {expected}");
        assert!((pos + neg).abs() < 1e-12, "{vi} V: {pos} and {neg}");
    }
}

/// Small signal: the diodes are a conductance `2·Is/VT` across C.
#[test]
fn small_signal_is_a_low_pass() {
    let (fs, amp) = (48_000.0, 1e-6);
    let d = DiodeModel::N914;
    let ir = DiodeClipper::new(fs, 0.0, d).get_impulse_response(4_800, amp);
    let gd = 2.0 * d.saturation_current / d.emission_voltage;
    let mut worst = 0.0_f64;
    for f in [20.0, 200.0, 1_000.0, 7_000.0, 20_000.0] {
        let s = bilinear_s(z_at(f, fs, 1.0), fs);
        let model =
            Cx::ONE / (Cx::real(1.0 + RESISTANCE * gd) + s * Cx::real(RESISTANCE * CAPACITANCE));
        worst = worst.max((dft(&ir, f, fs) * Cx::real(1.0 / amp) - model).abs());
    }
    println!("diode_clipper, small signal: max err {worst:.2e}");
    assert!(worst < 1e-6, "{worst:e}");
}

/// The gain scales the input; setters give the constructor's circuit.
#[test]
fn setters_match_constructor() {
    let x = test_signal(2_000);
    let scaled: Vec<f64> = x.iter().map(|v| 10.0 * v).collect();
    let mut a = DiodeClipper::new(48_000.0, 20.0, DiodeModel::N914);
    let mut b = DiodeClipper::new(48_000.0, 0.0, DiodeModel::N914);
    assert_eq!(a.process_signal(&x), b.process_signal(&scaled));

    b.set_gain_db(12.0);
    b.set_diodes(OTHER);
    b.set_sample_rate(96_000.0);
    let mut c = DiodeClipper::new(96_000.0, 12.0, OTHER);
    assert_eq!(b.process_signal(&x), c.process_signal(&x));
    assert_eq!(
        (b.gain_db(), b.diodes(), b.sample_rate()),
        (12.0, OTHER, 96_000.0)
    );
}
