// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Cost of one sample (tick) of every circuit of `srwdf::circuits`.
//!
//! For each circuit, a block of 4096 samples of white noise (fixed seed,
//! amplitude 1) goes through `process_sample` into a preallocated buffer, in
//! four cases:
//!
//! - `tick`: no parameter change;
//! - `same_value`: a setter called before every sample with the value it
//!   already has (the setter detects it, nothing is refreshed);
//! - `refresh_64`: the parameter alternates between two values every 64
//!   samples (one refresh of the tree every 64 samples);
//! - `refresh_1`: the parameter alternates at every sample (one refresh per
//!   sample);
//! - `refresh_all_1`: all the parameters that change the tree alternate
//!   together at every sample (circuits with more than one such parameter):
//!   still one refresh per sample, plus the work of every setter.
//!
//! criterion reports the time per block and, with the throughput set to the
//! block length, per sample. Run with
//! `cargo bench --features circuits --bench tick`; the results are recorded
//! in `BENCHMARKS.md`. The slowest single samples are measured by
//! `benches/latency.rs`.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use srwdf::circuit::Circuit;
use srwdf::circuits::diode_clipper::{DiodeClipper, DiodeModel};
use srwdf::circuits::{
    GatedResonator, PassiveApf, RcLadder, RcLowpass, RlcFilter, ToneStack, VoltageDivider,
};

const BLOCK: usize = 4096;
const FS: f64 = 44_100.0;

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

/// Sets every parameter that changes the tree: to the construction values
/// with `false`, to the other values with `true`.
type SetAll<C> = fn(&mut C, bool);

/// The cases for one circuit; `set` changes the benchmarked parameter,
/// `base` is its value at construction and `alt` the other value; `set_all`,
/// for circuits with more than one parameter, changes all of them.
fn bench_circuit<C: Circuit>(
    c: &mut Criterion,
    name: &str,
    mut circuit: C,
    set: fn(&mut C, f64),
    (base, alt): (f64, f64),
    set_all: Option<SetAll<C>>,
) {
    let input = noise(BLOCK);
    let mut output = vec![0.0; BLOCK];
    let mut group = c.benchmark_group(name);
    group.throughput(Throughput::Elements(BLOCK as u64));

    group.bench_function(BenchmarkId::from_parameter("tick"), |b| {
        b.iter(|| {
            for (y, &x) in output.iter_mut().zip(black_box(&input)) {
                *y = circuit.process_sample(x);
            }
            black_box(&output);
        })
    });

    group.bench_function(BenchmarkId::from_parameter("same_value"), |b| {
        b.iter(|| {
            for (y, &x) in output.iter_mut().zip(black_box(&input)) {
                set(&mut circuit, black_box(base));
                *y = circuit.process_sample(x);
            }
            black_box(&output);
        })
    });

    for every in [64, 1] {
        let mut toggle = false;
        group.bench_function(
            BenchmarkId::from_parameter(format!("refresh_{every}")),
            |b| {
                b.iter(|| {
                    for (i, (y, &x)) in output.iter_mut().zip(black_box(&input)).enumerate() {
                        if i % every == 0 {
                            toggle = !toggle;
                            set(&mut circuit, black_box(if toggle { alt } else { base }));
                        }
                        *y = circuit.process_sample(x);
                    }
                    black_box(&output);
                })
            },
        );
        set(&mut circuit, base);
    }

    if let Some(set_all) = set_all {
        let mut toggle = false;
        group.bench_function(BenchmarkId::from_parameter("refresh_all_1"), |b| {
            b.iter(|| {
                for (y, &x) in output.iter_mut().zip(black_box(&input)) {
                    toggle = !toggle;
                    set_all(&mut circuit, black_box(toggle));
                    *y = circuit.process_sample(x);
                }
                black_box(&output);
            })
        });
        set_all(&mut circuit, false);
    }
    group.finish();
}

fn benches(c: &mut Criterion) {
    bench_circuit(
        c,
        "rc_lowpass",
        RcLowpass::new(FS, 1_000.0),
        RcLowpass::set_cutoff,
        (1_000.0, 1_100.0),
        None,
    );
    bench_circuit(
        c,
        "voltage_divider",
        VoltageDivider::new(FS, 1e5, 1e5),
        VoltageDivider::set_r1,
        (1e5, 1.1e5),
        Some(|vd, t| {
            let r = if t { 1.1e5 } else { 1e5 };
            vd.set_r1(r);
            vd.set_r2(r);
        }),
    );
    bench_circuit(
        c,
        "rc_ladder",
        RcLadder::new(FS, 1_000.0),
        RcLadder::set_cutoff,
        (1_000.0, 1_100.0),
        None,
    );
    bench_circuit(
        c,
        "rlc_filter",
        RlcFilter::new(FS, 1_000.0, 5.0),
        RlcFilter::set_frequency,
        (1_000.0, 1_100.0),
        Some(|filter, t| {
            filter.set_frequency(if t { 1_100.0 } else { 1_000.0 });
            filter.set_q(if t { 6.0 } else { 5.0 });
        }),
    );
    bench_circuit(
        c,
        "tone_stack",
        ToneStack::new(FS, 0.5, 0.5, 0.5),
        ToneStack::set_bass,
        (0.5, 0.6),
        Some(|stack, t| {
            let v = if t { 0.6 } else { 0.5 };
            stack.set_bass(v);
            stack.set_mid(v);
            stack.set_treble(v);
        }),
    );
    bench_circuit(
        c,
        "diode_clipper",
        DiodeClipper::new(FS, 20.0, DiodeModel::N914),
        |clipper, emission_voltage| {
            clipper.set_diodes(DiodeModel {
                emission_voltage,
                ..DiodeModel::N914
            })
        },
        (45.3e-3, 50e-3),
        None,
    );
    let mut resonator = GatedResonator::new(FS, 1_000.0, 5.0);
    resonator.set_gate(true);
    bench_circuit(
        c,
        "gated_resonator",
        resonator,
        GatedResonator::set_frequency,
        (1_000.0, 1_100.0),
        Some(|resonator, t| {
            resonator.set_frequency(if t { 1_100.0 } else { 1_000.0 });
            resonator.set_q(if t { 6.0 } else { 5.0 });
        }),
    );
    bench_circuit(
        c,
        "passive_apf",
        PassiveApf::new(FS, 1_000.0),
        PassiveApf::set_cutoff,
        (1_000.0, 1_100.0),
        None,
    );
}

criterion_group!(tick, benches);
criterion_main!(tick);
