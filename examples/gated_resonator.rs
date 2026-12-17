// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Gated resonator example: three percussive hits.
//!
//! The circuit is [`srwdf::circuits::GatedResonator`] at 48 kHz, with a
//! constant input of 1 V. For every hit the gate stays on for 20 ms and off
//! for 480 ms; frequency and Q change between hits. The program prints the
//! peak of the ringing, its frequency, measured from the zero crossings, and
//! the time it takes to fall by 60 dB, from the decay over ten periods.
//!
//! Requires the `circuits` feature. Run with:
//! ```bash
//! cargo run --example gated_resonator --features circuits
//! ```

#![deny(unused_must_use)]

use srwdf::circuit::Circuit;
use srwdf::circuits::GatedResonator;

const FS: f64 = 48_000.0;
const GATE_ON: usize = 960;
const GATE_OFF: usize = 23_040;
/// (frequency in Hz, Q) of every hit.
const HITS: [(f64, f64); 3] = [(400.0, 40.0), (250.0, 30.0), (150.0, 20.0)];

/// Upward zero crossings of `y`, in samples, linearly interpolated.
fn zero_crossings(y: &[f64]) -> Vec<f64> {
    y.windows(2)
        .enumerate()
        .filter(|(_, w)| w[0] < 0.0 && w[1] >= 0.0)
        .map(|(n, w)| n as f64 - w[0] / (w[1] - w[0]))
        .collect()
}

fn peak(y: &[f64]) -> f64 {
    y.iter().fold(0.0, |m, v| m.max(v.abs()))
}

pub fn main() {
    println!("f (Hz)     Q   peak (V)   measured f (Hz)   -60 dB in (ms)");
    let mut drum = GatedResonator::new(FS, HITS[0].0, HITS[0].1);
    for (frequency, q) in HITS {
        drum.set_frequency(frequency);
        drum.set_q(q);
        drum.set_gate(true);
        for _ in 0..GATE_ON {
            drum.process_sample(1.0);
        }
        drum.set_gate(false);
        let y: Vec<f64> = (0..GATE_OFF).map(|_| drum.process_sample(1.0)).collect();

        let zeros = zero_crossings(&y);
        let period = (zeros[10] - zeros[0]) / 10.0;
        // Peaks of two periods, ten periods apart.
        let one = period.ceil() as usize;
        let (start, end) = (zeros[0] as usize, zeros[10] as usize);
        let drop_db = 20.0 * (peak(&y[start..start + one]) / peak(&y[end..end + one])).log10();
        println!(
            "{frequency:>6} {q:>5} {:>10.3} {:>17.2} {:>16.1}",
            peak(&y),
            FS / period,
            60.0 / drop_db * 10.0 * period / FS * 1e3
        );
    }
}
