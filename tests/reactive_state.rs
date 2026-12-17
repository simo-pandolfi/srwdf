// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `Capacitor::set_state` and `Inductor::set_state`: reactive leaves started
//! at rest with a given voltage or current (initial conditions).
//!
//! For each element:
//! * the leaf alone: next reflected wave, port voltage and current, reset;
//! * free decay through a resistor from the set state, against the
//!   trapezoidal rule (the bilinear element) started at rest;
//! * a source that holds the set state: the circuit starts at its DC point
//!   and stays there (no transient);
//! * `set_state(0)` on a used element: the same response as a new circuit.
//!
//! Run with `--nocapture` to print the error metrics.

#![deny(unused_must_use)]

use srwdf::adaptors::RootParallelNAdaptor;
use srwdf::elements::{Capacitor, Inductor, ResistiveVoltageSource};
use srwdf::node::{WdfNode, WdfRoot, wave_to_current};

const FS: f64 = 48_000.0;
const R: f64 = 1_000.0;
const C: f64 = 1e-6;
const L: f64 = 0.1;
const V0: f64 = 2.5;
const N_SAMPLES: usize = 2_000;

/// Source with resistance `R` in parallel with a capacitor.
type Rc = RootParallelNAdaptor<(ResistiveVoltageSource, Capacitor), 2>;
/// Source with resistance `R` in parallel with an inductor.
type Rl = RootParallelNAdaptor<(ResistiveVoltageSource, Inductor), 2>;

fn rc() -> Rc {
    RootParallelNAdaptor::new((ResistiveVoltageSource::new(R), Capacitor::new(C, FS)))
}

fn rl() -> Rl {
    RootParallelNAdaptor::new((ResistiveVoltageSource::new(R), Inductor::new(L, FS)))
}

fn current<T: WdfNode>(x: &T) -> f64 {
    wave_to_current(x.a_wave(), x.b_wave(), x.port_resistance())
}

// ── Capacitor ───────────────────────────────────────────────────────────────

#[test]
fn capacitor_leaf_at_rest() {
    let mut c = Capacitor::new(C, FS);
    c.set_state(V0);
    assert_eq!(c.state(), V0);
    assert_eq!(c.wave_to_voltage(), V0);
    assert_eq!(current(&c), 0.0);
    assert!(!c.has_pending(), "set_state is not an impedance change");
    assert_eq!(c.reflected_wave(), V0);
    c.reset();
    assert_eq!((c.state(), c.a_wave(), c.b_wave()), (0.0, 0.0, 0.0));
}

/// Charged to V0, discharged through R by a 0 V source. Trapezoidal rule
/// from rest (no capacitor current before the first sample), with
/// `k = 1/(2·R·C·fs)`: `v[0] = V0/(1 + k)`, `v[n] = v[n−1]·(1 − k)/(1 + k)`.
#[test]
fn capacitor_discharge_matches_trapezoid() {
    let mut circuit = rc();
    circuit.ports.1.set_state(V0);
    let k = 1.0 / (2.0 * R * C * FS);
    let ratio = (1.0 - k) / (1.0 + k);
    let mut v_ref = V0 / (1.0 + k);
    let mut worst: f64 = 0.0;
    for _ in 0..N_SAMPLES {
        circuit.ports.0.set_voltage(0.0);
        circuit.cycle();
        worst = worst.max((circuit.ports.1.wave_to_voltage() - v_ref).abs());
        v_ref *= ratio;
    }
    println!("capacitor discharge: max |v − v_ref| = {worst:.3e} V (V0 = {V0} V)");
    assert!(worst < 1e-14);
}

/// Source at V0 and capacitor charged to V0: no transient.
#[test]
fn capacitor_starts_at_dc_point() {
    let mut circuit = rc();
    circuit.ports.1.set_state(V0);
    let (mut dv, mut di): (f64, f64) = (0.0, 0.0);
    for _ in 0..N_SAMPLES {
        circuit.ports.0.set_voltage(V0);
        circuit.cycle();
        dv = dv.max((circuit.ports.1.wave_to_voltage() - V0).abs());
        di = di.max(current(&circuit.ports.1).abs());
    }
    println!("capacitor DC start: max |v − V0| = {dv:.3e} V, max |i| = {di:.3e} A");
    assert!(dv < 1e-15 && di < 1e-18);
}

/// `set_state(0.0)` on a used capacitor: same response as a new circuit.
#[test]
fn capacitor_zero_state_equals_new() {
    let mut used = rc();
    for _ in 0..100 {
        used.ports.0.set_voltage(1.0);
        used.cycle();
    }
    used.ports.1.set_state(0.0);
    let mut new = rc();
    for n in 0..N_SAMPLES {
        let x = if n % 200 < 100 { 1.0 } else { -1.0 };
        used.ports.0.set_voltage(x);
        new.ports.0.set_voltage(x);
        used.cycle();
        new.cycle();
        assert_eq!(
            used.ports.1.wave_to_voltage(),
            new.ports.1.wave_to_voltage()
        );
    }
}

// ── Inductor ────────────────────────────────────────────────────────────────

#[test]
fn inductor_leaf_at_rest() {
    let i0 = V0 / R;
    let mut l = Inductor::new(L, FS);
    l.set_state(i0);
    assert_eq!(l.wave_to_voltage(), 0.0);
    assert!((current(&l) - i0).abs() < 1e-18);
    assert!((l.state() / l.port_resistance() - i0).abs() < 1e-18);
    assert!(!l.has_pending(), "set_state is not an impedance change");
    assert_eq!(l.reflected_wave(), -i0 * l.port_resistance());
    l.reset();
    assert_eq!((l.state(), l.a_wave(), l.b_wave()), (0.0, 0.0, 0.0));
}

/// Current I0 at rest, decaying through R (0 V source). With the node
/// voltage `v = −R·i`, the trapezoidal rule from rest (no inductor voltage
/// before the first sample) and `k = R/(2·L·fs)`: `i[0] = I0/(1 + k)`,
/// `i[n] = i[n−1]·(1 − k)/(1 + k)`.
#[test]
fn inductor_decay_matches_trapezoid() {
    let i0 = 2e-3;
    let mut circuit = rl();
    circuit.ports.1.set_state(i0);
    let k = R / (2.0 * L * FS);
    let ratio = (1.0 - k) / (1.0 + k);
    let mut i_ref = i0 / (1.0 + k);
    let mut worst: f64 = 0.0;
    for _ in 0..N_SAMPLES {
        circuit.ports.0.set_voltage(0.0);
        circuit.cycle();
        worst = worst.max((current(&circuit.ports.1) - i_ref).abs());
        i_ref *= ratio;
    }
    println!("inductor decay: max |i − i_ref| = {worst:.3e} A (I0 = {i0} A)");
    assert!(worst < 1e-17);
}

/// Source at V0 behind R and inductor carrying V0/R: no transient (zero
/// voltage, constant current).
#[test]
fn inductor_starts_at_dc_point() {
    let i0 = V0 / R;
    let mut circuit = rl();
    circuit.ports.1.set_state(i0);
    let (mut dv, mut di): (f64, f64) = (0.0, 0.0);
    for _ in 0..N_SAMPLES {
        circuit.ports.0.set_voltage(V0);
        circuit.cycle();
        dv = dv.max(circuit.ports.1.wave_to_voltage().abs());
        di = di.max((current(&circuit.ports.1) - i0).abs());
    }
    println!("inductor DC start: max |v| = {dv:.3e} V, max |i − I0| = {di:.3e} A");
    assert!(dv < 1e-12 && di < 1e-17);
}

/// `set_state(0.0)` on a used inductor: same response as a new circuit.
#[test]
fn inductor_zero_state_equals_new() {
    let mut used = rl();
    for _ in 0..100 {
        used.ports.0.set_voltage(1.0);
        used.cycle();
    }
    used.ports.1.set_state(0.0);
    let mut new = rl();
    for n in 0..N_SAMPLES {
        let x = if n % 200 < 100 { 1.0 } else { -1.0 };
        used.ports.0.set_voltage(x);
        new.ports.0.set_voltage(x);
        used.cycle();
        new.cycle();
        assert_eq!(current(&used.ports.1), current(&new.ports.1));
    }
}
