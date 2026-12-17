// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! No heap allocation in the sample loop: for every circuit of
//! `srwdf::circuits`, `process_sample` with and without parameter changes
//! (setters with the same value, and with a new value at every sample, so the
//! tree is refreshed at every sample) must not allocate.
//!
//! The global allocator of this test binary counts the allocations made by
//! the current thread while counting is enabled; the other test binaries are
//! not affected.

#![cfg(feature = "circuits")]
#![deny(unused_must_use)]

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use srwdf::circuit::Circuit;
use srwdf::circuits::diode_clipper::{DiodeClipper, DiodeModel};
use srwdf::circuits::{
    GatedResonator, PassiveApf, RcLadder, RcLowpass, RlcFilter, ToneStack, VoltageDivider,
};

thread_local! {
    static COUNTING: Cell<bool> = const { Cell::new(false) };
    static ALLOCATIONS: Cell<usize> = const { Cell::new(0) };
}

/// System allocator that counts allocations and reallocations of the current
/// thread while counting is enabled.
struct CountingAllocator;

impl CountingAllocator {
    fn record() {
        // `try_with`: the thread-local may already be gone at thread exit.
        let _ = COUNTING.try_with(|counting| {
            if counting.get() {
                let _ = ALLOCATIONS.try_with(|n| n.set(n.get() + 1));
            }
        });
    }
}

// SAFETY: every call is forwarded unchanged to `System`; the counter only
// touches thread-local `Cell`s with const initialisers, which do not allocate.
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        Self::record();
        // SAFETY: same contract as the caller's.
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        Self::record();
        // SAFETY: same contract as the caller's.
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        Self::record();
        // SAFETY: same contract as the caller's.
        unsafe { System.realloc(ptr, layout, new_size) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: same contract as the caller's.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static GLOBAL: CountingAllocator = CountingAllocator;

/// Allocations made by `f` on this thread.
fn allocations_in(f: impl FnOnce()) -> usize {
    ALLOCATIONS.with(|n| n.set(0));
    COUNTING.with(|c| c.set(true));
    f();
    COUNTING.with(|c| c.set(false));
    ALLOCATIONS.with(|n| n.get())
}

const SAMPLES: usize = 10_000;

/// Run the sample loop of `circuit` in three cases (no change, setter with
/// the same value, a new value at every sample) and check that none
/// allocates.
fn check<C: Circuit>(name: &str, mut circuit: C, set: fn(&mut C, f64), base: f64, alt: f64) {
    let input: Vec<f64> = (0..SAMPLES).map(|n| ((n as f64) * 0.37).sin()).collect();
    let mut output = vec![0.0; SAMPLES];
    // Warm-up outside the counted section.
    for &x in &input[..64] {
        let _ = circuit.process_sample(x);
    }
    let plain = allocations_in(|| {
        for (y, &x) in output.iter_mut().zip(&input) {
            *y = circuit.process_sample(x);
        }
    });
    let same = allocations_in(|| {
        for (y, &x) in output.iter_mut().zip(&input) {
            set(&mut circuit, base);
            *y = circuit.process_sample(x);
        }
    });
    let changed = allocations_in(|| {
        for (i, (y, &x)) in output.iter_mut().zip(&input).enumerate() {
            set(&mut circuit, if i % 2 == 0 { alt } else { base });
            *y = circuit.process_sample(x);
        }
    });
    println!("{name}: allocations {plain} / {same} / {changed} (tick / same value / refresh)");
    assert_eq!(
        (plain, same, changed),
        (0, 0, 0),
        "{name} allocates in the sample loop"
    );
    assert!(
        output.iter().all(|y| y.is_finite()),
        "{name}: non-finite output"
    );
}

/// The counter itself works: a `Vec` allocation is seen.
#[test]
fn counter_sees_allocations() {
    let n = allocations_in(|| {
        let v: Vec<u64> = Vec::with_capacity(16);
        std::hint::black_box(&v);
    });
    assert_eq!(n, 1);
}

#[test]
fn no_allocation_in_the_sample_loop() {
    const FS: f64 = 44_100.0;
    check(
        "rc_lowpass",
        RcLowpass::new(FS, 1_000.0),
        RcLowpass::set_cutoff,
        1_000.0,
        1_100.0,
    );
    check(
        "voltage_divider",
        VoltageDivider::new(FS, 1e5, 1e5),
        VoltageDivider::set_r1,
        1e5,
        1.1e5,
    );
    check(
        "rc_ladder",
        RcLadder::new(FS, 1_000.0),
        RcLadder::set_cutoff,
        1_000.0,
        1_100.0,
    );
    check(
        "rlc_filter",
        RlcFilter::new(FS, 1_000.0, 5.0),
        RlcFilter::set_frequency,
        1_000.0,
        1_100.0,
    );
    check(
        "tone_stack",
        ToneStack::new(FS, 0.5, 0.5, 0.5),
        ToneStack::set_bass,
        0.5,
        0.6,
    );
    check(
        "diode_clipper",
        DiodeClipper::new(FS, 0.0, DiodeModel::N914),
        set_emission_voltage,
        45.3e-3,
        50e-3,
    );
    check(
        "gated_resonator",
        GatedResonator::new(FS, 1_000.0, 5.0),
        set_frequency_and_gate,
        1_000.0,
        1_100.0,
    );
    check(
        "passive_apf",
        PassiveApf::new(FS, 1_000.0),
        PassiveApf::set_cutoff,
        1_000.0,
        1_100.0,
    );
}

/// Change the frequency and toggle the gate.
fn set_frequency_and_gate(resonator: &mut GatedResonator, frequency: f64) {
    resonator.set_frequency(frequency);
    resonator.set_gate(!resonator.gate());
}

/// The diode parameter changed in the test.
fn set_emission_voltage(clipper: &mut DiodeClipper, emission_voltage: f64) {
    clipper.set_diodes(DiodeModel {
        emission_voltage,
        ..DiodeModel::N914
    });
}
