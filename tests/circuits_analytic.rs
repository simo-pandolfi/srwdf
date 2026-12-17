// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! The circuits ported from pywdf against models independent of it: an
//! analytic response discretised with the bilinear transform (the
//! discretisation of the WDF capacitors, so the two must agree to rounding).
//! The other circuits of `srwdf::circuits` have their own test files. Run
//! with `--nocapture` to see the measured errors (they are reported in
//! `VALIDATION.md`).

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

mod common;

use std::f64::consts::PI;

use common::{check, rc_lowpass_bilinear, test_signal};
use srwdf::circuit::Circuit;
use srwdf::circuits::passive_apf::PassiveApf;
use srwdf::circuits::rc_lowpass::{self as rc, RcLowpass};
use srwdf::circuits::voltage_divider::VoltageDivider;

/// Tolerance on the responses (absolute, of order 1).
const TOL: f64 = 1e-12;

// ── RC low-pass ──────────────────────────────────────────────────────────────

/// `RcLowpass` against the bilinear RC recursion (`common`).
#[test]
fn rc_lowpass_matches_bilinear() {
    let x = test_signal(44_100);
    for (fs, cutoff) in [(44_100.0, 1_000.0), (48_000.0, 100.0), (44_100.0, 15_000.0)] {
        let r = 1.0 / (2.0 * PI * rc::CAPACITANCE * cutoff);
        let y = RcLowpass::new(fs, cutoff).process_signal(&x);
        let reference = rc_lowpass_bilinear(r, rc::CAPACITANCE, fs, &x);
        check(
            &format!("rc_lowpass fs {fs} cutoff {cutoff}"),
            &y,
            &reference,
            TOL,
        );
    }
}

// ── Voltage divider ──────────────────────────────────────────────────────────

/// `VoltageDivider`: the output is the R1 port voltage, `−x·R1/(R1 + R2)`
/// (sign of the series adaptor, as pywdf), sample by sample.
#[test]
fn voltage_divider_matches_ratio() {
    let x = test_signal(44_100);
    for (r1, r2) in [
        (1e3, 3e3),
        (1e5, 1e10),
        (1e-3, 1e9),
        (1e9, 1e-3),
        (4.7e3, 4.7e3),
        (1.0, 1e6),
    ] {
        let y = VoltageDivider::new(44_100.0, r1, r2).process_signal(&x);
        let k = -r1 / (r1 + r2);
        let reference: Vec<f64> = x.iter().map(|v| k * v).collect();
        check(
            &format!("voltage_divider R1 {r1:e} R2 {r2:e}"),
            &y,
            &reference,
            TOL,
        );
    }
}

// ── Passive all-pass (E12, E13) ──────────────────────────────────────────────

/// The response is
/// the bilinear image of `(1 − sτ)/(1 + sτ)`, τ = 1/cutoff (cutoff in
/// rad/s), a first-order recursion, sample by sample.
#[test]
fn passive_apf_matches_bilinear_all_pass() {
    let fs = 48_000.0;
    for &cutoff in &[100.0, 1_000.0, 8_000.0] {
        let mut apf = PassiveApf::new(fs, cutoff);
        let n = 48_000;
        let ir = apf.get_impulse_response(n, 1.0);
        // Bilinear image of (1 − sτ)/(1 + sτ), τ = 1/cutoff:
        // H(z) = (b0 + b1 z⁻¹)/(1 + a1 z⁻¹), first-order recursion.
        let k = 2.0 * fs / cutoff;
        let (b0, b1, a1) = ((1.0 - k) / (1.0 + k), 1.0, (1.0 - k) / (1.0 + k));
        let mut y1 = 0.0;
        let mut x1 = 0.0;
        for (i, &h) in ir.iter().enumerate() {
            let x = if i == 0 { 1.0 } else { 0.0 };
            let y = b0 * x + b1 * x1 - a1 * y1;
            assert!((h - y).abs() < TOL, "cutoff {cutoff} n {i}: {h} vs {y}");
            (x1, y1) = (x, y);
        }
    }
}
