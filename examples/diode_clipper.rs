// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Diode clipper example: a non-linear root.
//!
//! The circuit is [`srwdf::circuits::DiodeClipper`] with N914 diodes, at
//! 384 kHz (8 × 48 kHz, to keep aliasing low). The program prints, for a
//! 1 kHz sine of amplitude 1 V and several input gains, the output peak and
//! the levels of the third and fifth harmonics relative to the fundamental.
//! The clipper is symmetric, so there are no even harmonics.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example diode_clipper --features circuits
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::diode_clipper::{DiodeClipper, DiodeModel};

const FS: f64 = 384_000.0;
const FREQUENCY: f64 = 1_000.0;
const GAINS_DB: [f64; 5] = [-20.0, 0.0, 10.0, 20.0, 40.0];

/// Amplitude of the component of `y` at `f` (Hz); `y` must hold a whole
/// number of periods.
fn amplitude(y: &[f64], f: f64) -> f64 {
    let w = 2.0 * std::f64::consts::PI * f / FS;
    let (mut re, mut im) = (0.0, 0.0);
    for (n, &v) in y.iter().enumerate() {
        let (sin, cos) = (w * n as f64).sin_cos();
        re += v * cos;
        im -= v * sin;
    }
    2.0 * re.hypot(im) / y.len() as f64
}

pub fn main() {
    let period = (FS / FREQUENCY) as usize;
    let w = 2.0 * std::f64::consts::PI * FREQUENCY / FS;
    let x: Vec<f64> = (0..20 * period).map(|n| (w * n as f64).sin()).collect();

    println!("gain (dB)   peak (V)   3rd (dB)   5th (dB)");
    let mut clipper = DiodeClipper::new(FS, 0.0, DiodeModel::N914);
    for gain_db in GAINS_DB {
        clipper.set_gain_db(gain_db);
        let y = clipper.process_signal(&x);
        // Steady state: the last ten periods.
        let steady = &y[10 * period..];
        let peak = steady.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let fundamental = amplitude(steady, FREQUENCY);
        let relative = |k: f64| 20.0 * (amplitude(steady, k * FREQUENCY) / fundamental).log10();
        println!(
            "{gain_db:>9} {peak:>10.4} {:>10.1} {:>10.1}",
            relative(3.0),
            relative(5.0)
        );
    }
}
