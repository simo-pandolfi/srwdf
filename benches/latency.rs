// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Time of single samples, to see the peak of the sample where a parameter
//! change is applied (criterion, in `benches/tick.rs`, reports block
//! medians).
//!
//! For each circuit of `srwdf::circuits`, 200 000 samples of white noise go
//! through `process_sample`; every 64 samples all the parameters that change
//! the tree take a new value before the sample (one refresh). Every sample is
//! timed on its own with `std::time::Instant`, and the samples with and
//! without a refresh are reported separately: median, 99th percentile and
//! maximum, in ns. The figures include the cost of reading the clock, given
//! on the first line (median of empty measurements), and are multiples of its
//! resolution (smallest non-zero interval seen, second line): 100 ns on
//! Windows, where then only the 99th percentile and the maximum are
//! meaningful. The maximum includes interrupts and scheduling of the
//! operating system, so it varies from run to run. Run with
//!
//! ```text
//! cargo bench --features circuits --bench latency
//! ```
//!
//! The results are recorded in `BENCHMARKS.md`.

use std::hint::black_box;
use std::time::Instant;

use srwdf::circuit::Circuit;
use srwdf::circuits::diode_clipper::{DiodeClipper, DiodeModel};
use srwdf::circuits::{
    GatedResonator, PassiveApf, RcLadder, RcLowpass, RlcFilter, ToneStack, VoltageDivider,
};

const FS: f64 = 44_100.0;
const SAMPLES: usize = 200_000;
const EVERY: usize = 64;

/// White noise in [−1, 1) from a 64-bit linear congruential generator.
fn noise(n: usize) -> Vec<f64> {
    let mut state: u64 = 0x2545_F491_4F6C_DD1D;
    (0..n)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        })
        .collect()
}

/// Median, 99th percentile and maximum of `t` (sorted in place).
fn stats(t: &mut [u32]) -> (u32, u32, u32) {
    t.sort_unstable();
    let at = |q: f64| t[((t.len() - 1) as f64 * q).round() as usize];
    (at(0.5), at(0.99), t[t.len() - 1])
}

/// Elapsed time in ns between two instants, saturated to `u32`.
fn ns(start: Instant, end: Instant) -> u32 {
    u32::try_from((end - start).as_nanos()).unwrap_or(u32::MAX)
}

/// Resolution above which the medians are not meaningful (ns).
const COARSE_CLOCK: u32 = 50;

/// Median cost of reading the clock twice with nothing in between, and
/// resolution of the clock (smallest non-zero interval seen).
fn clock() -> (u32, u32) {
    let mut t: Vec<u32> = (0..SAMPLES)
        .map(|_| {
            let start = Instant::now();
            ns(start, black_box(Instant::now()))
        })
        .collect();
    let resolution = t.iter().copied().filter(|&d| d > 0).min().unwrap_or(0);
    (stats(&mut t).0, resolution)
}

/// Time every sample of `circuit`; `set_all` changes all the parameters
/// (`true`: the other values, `false`: the construction values).
fn measure<C: Circuit>(name: &str, mut circuit: C, set_all: fn(&mut C, bool)) {
    let input = noise(SAMPLES);
    let mut plain = Vec::with_capacity(SAMPLES);
    let mut refresh = Vec::with_capacity(SAMPLES / EVERY + 1);
    for &x in &input[..4096] {
        black_box(circuit.process_sample(x));
    }
    let mut toggle = false;
    for (i, &x) in input.iter().enumerate() {
        let change = i % EVERY == 0;
        if change {
            toggle = !toggle;
        }
        let start = Instant::now();
        if change {
            set_all(&mut circuit, black_box(toggle));
        }
        black_box(circuit.process_sample(black_box(x)));
        let t = ns(start, Instant::now());
        if change {
            refresh.push(t);
        } else {
            plain.push(t);
        }
    }
    let (p50, p99, max) = stats(&mut plain);
    let (r50, r99, rmax) = stats(&mut refresh);
    println!("| `{name}` | {p50} | {p99} | {max} | {r50} | {r99} | {rmax} |");
}

fn main() {
    let (overhead, resolution) = clock();
    println!("clock overhead (median of {SAMPLES} empty measurements): {overhead} ns");
    println!("clock resolution (smallest non-zero interval): {resolution} ns");
    if resolution > COARSE_CLOCK {
        println!(
            "warning: the clock resolution is coarser than {COARSE_CLOCK} ns: the figures are multiples of it \
             and the medians are not meaningful; use the 99th percentile and the maximum"
        );
    }
    println!("{SAMPLES} samples per circuit, all parameters changed every {EVERY} samples; ns");
    println!();
    println!("| Circuit | median | p99 | max | median (refresh) | p99 (refresh) | max (refresh) |");
    println!("|---|---|---|---|---|---|---|");
    measure("rc_lowpass", RcLowpass::new(FS, 1_000.0), |rc, t| {
        rc.set_cutoff(if t { 1_100.0 } else { 1_000.0 })
    });
    measure(
        "voltage_divider",
        VoltageDivider::new(FS, 1e5, 1e5),
        |vd, t| {
            let r = if t { 1.1e5 } else { 1e5 };
            vd.set_r1(r);
            vd.set_r2(r);
        },
    );
    measure("rc_ladder", RcLadder::new(FS, 1_000.0), |ladder, t| {
        ladder.set_cutoff(if t { 1_100.0 } else { 1_000.0 })
    });
    measure(
        "rlc_filter",
        RlcFilter::new(FS, 1_000.0, 5.0),
        |filter, t| {
            filter.set_frequency(if t { 1_100.0 } else { 1_000.0 });
            filter.set_q(if t { 6.0 } else { 5.0 });
        },
    );
    measure(
        "tone_stack",
        ToneStack::new(FS, 0.5, 0.5, 0.5),
        |stack, t| {
            let v = if t { 0.6 } else { 0.5 };
            stack.set_bass(v);
            stack.set_mid(v);
            stack.set_treble(v);
        },
    );
    measure(
        "diode_clipper",
        DiodeClipper::new(FS, 20.0, DiodeModel::N914),
        |clipper, t| {
            clipper.set_diodes(DiodeModel {
                emission_voltage: if t { 50e-3 } else { 45.3e-3 },
                ..DiodeModel::N914
            });
        },
    );
    let mut resonator = GatedResonator::new(FS, 1_000.0, 5.0);
    resonator.set_gate(true);
    measure("gated_resonator", resonator, |resonator, t| {
        resonator.set_frequency(if t { 1_100.0 } else { 1_000.0 });
        resonator.set_q(if t { 6.0 } else { 5.0 });
    });
    measure("passive_apf", PassiveApf::new(FS, 1_000.0), |apf, t| {
        apf.set_cutoff(if t { 1_100.0 } else { 1_000.0 })
    });
}
