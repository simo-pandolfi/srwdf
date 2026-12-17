// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! `RootSwitch`: a switch at the root of a tree (pywdf `Switch`).
//!
//! Closed, it must behave as an ideal short: same output as an
//! `IdealVoltageSource` at 0 V, and the bilinear RC response for a resistive
//! source charging a capacitor. Open, no current flows. Toggling must agree
//! with a resistor switched between a tiny and a huge value, in series under
//! a 0 V ideal source: a non-ideal switch, whose leakage current sets the
//! error (it scales as 1 / R_OFF).
//!
//! The leaf `Switch` is the same switched resistor with fixed values
//! (`1e-15` Ω / `1e15` Ω, see `tests/switch_leaf.rs`); here the reference is
//! a `Resistor`, so that the leakage can be chosen.

#![deny(unused_must_use)]

mod common;

use common::{check, rc_lowpass_bilinear, test_signal};
use srwdf::adaptors::SeriesAdaptor;
use srwdf::elements::{
    Capacitor, IdealVoltageSource, Inductor, ResistiveVoltageSource, Resistor, RootSwitch,
};
use srwdf::node::{WdfNode, WdfRoot};

const FS: f64 = 48_000.0;
const N_SAMPLES: usize = 4_000;
const R: f64 = 1_000.0;
const C: f64 = 1e-6;
/// Resistances of the non-ideal reference switch (Ω).
const R_ON: f64 = 1e-12;
const R_OFF: f64 = 1e18;

/// Series loop: resistive source, capacitor, inductor.
type Loop = SeriesAdaptor<SeriesAdaptor<ResistiveVoltageSource, Capacitor>, Inductor>;

fn new_loop() -> Loop {
    SeriesAdaptor::new(
        SeriesAdaptor::new(ResistiveVoltageSource::new(R), Capacitor::new(C, FS)),
        Inductor::new(0.1, FS),
    )
}

/// Assert equality with `==` (so that `0.0 == -0.0`): `-a` and `-a + 2·0`
/// differ only in the sign of a zero.
fn assert_values_eq(label: &str, a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert!(x == y, "{label}: sample {k}: {x:e} != {y:e}");
    }
}

#[test]
fn closed_matches_ideal_source_at_zero_volts() {
    let x = test_signal(N_SAMPLES);
    let mut sw = RootSwitch::new(new_loop(), true);
    let mut vs = IdealVoltageSource::new(new_loop());
    let (mut y_sw, mut y_vs) = (Vec::new(), Vec::new());
    for (k, &xk) in x.iter().enumerate() {
        if k == N_SAMPLES / 3 {
            // Impedance change mid-run: both roots refresh the same tree.
            if sw.next.p1.p2.set_capacitance(2.2e-6) {
                sw.request_refresh();
            }
            if vs.next.p1.p2.set_capacitance(2.2e-6) {
                vs.request_refresh();
            }
        }
        sw.next.p1.p1.set_voltage(xk);
        vs.next.p1.p1.set_voltage(xk);
        sw.cycle();
        vs.cycle();
        y_sw.push(sw.next.p1.p2.wave_to_voltage());
        y_vs.push(vs.next.p1.p2.wave_to_voltage());
    }
    assert_values_eq("RootSwitch closed vs IdealVoltageSource(0)", &y_sw, &y_vs);
}

#[test]
fn closed_rc_matches_bilinear_response() {
    let x = test_signal(N_SAMPLES);
    let mut root = RootSwitch::new(
        SeriesAdaptor::new(ResistiveVoltageSource::new(R), Capacitor::new(C, FS)),
        true,
    );
    let y: Vec<f64> = x
        .iter()
        .map(|&xk| {
            root.next.p1.set_voltage(xk);
            root.cycle();
            // The series adaptor gives the capacitor the opposite polarity.
            -root.next.p2.wave_to_voltage()
        })
        .collect();
    check(
        "RootSwitch closed, RC vs bilinear",
        &y,
        &rc_lowpass_bilinear(R, C, FS, &x),
        1e-12,
    );
}

#[test]
fn open_lets_no_current_flow() {
    let x = test_signal(N_SAMPLES);
    let mut root = RootSwitch::new(new_loop(), false);
    for &xk in &x {
        root.next.p1.p1.set_voltage(xk);
        root.cycle();
        let cap = &root.next.p1.p2;
        let i = srwdf::node::wave_to_current(cap.a_wave(), cap.b_wave(), cap.port_resistance());
        assert_eq!(i, 0.0, "current through the open loop");
        assert_eq!(cap.wave_to_voltage(), 0.0, "capacitor never charged");
        // The whole source voltage appears across the switch.
        assert_eq!(root.wave_to_voltage().abs(), xk.abs());
    }
}

#[test]
fn toggling_matches_switched_resistor_in_series() {
    let x = test_signal(N_SAMPLES);
    let mut root = RootSwitch::new(new_loop(), true);
    let mut reference =
        IdealVoltageSource::new(SeriesAdaptor::new(new_loop(), Resistor::new(R_ON)));
    let (mut y_root, mut y_ref) = (Vec::new(), Vec::new());
    for (k, &xk) in x.iter().enumerate() {
        if k > 0 && k % 500 == 0 {
            let closed = !root.is_closed();
            root.set_closed(closed);
            let r = if closed { R_ON } else { R_OFF };
            if reference.next.p2.set_resistance(r) {
                reference.request_refresh();
            }
        }
        root.next.p1.p1.set_voltage(xk);
        reference.next.p1.p1.p1.set_voltage(xk);
        root.cycle();
        reference.cycle();
        y_root.push(root.next.p1.p2.wave_to_voltage());
        y_ref.push(reference.next.p1.p1.p2.wave_to_voltage());
    }
    check(
        "RootSwitch vs switched resistor in series, 7 toggles",
        &y_root,
        &y_ref,
        1e-12,
    );
}

#[test]
fn set_closed_and_reset() {
    let mut root = RootSwitch::new(new_loop(), true);
    assert!(root.is_closed());
    root.set_closed(true); // unchanged: harmless
    assert!(root.is_closed());
    root.set_closed(false);
    root.next.p1.p1.set_voltage(1.0);
    root.cycle();
    assert_ne!(root.wave_to_voltage(), 0.0);
    root.reset();
    // Waves cleared, switch state kept.
    assert_eq!(root.wave_to_voltage(), 0.0);
    assert!(!root.is_closed());
}

#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "not marked")]
fn unmarked_root_with_pending_change_panics_in_debug() {
    let mut root = RootSwitch::new(new_loop(), true);
    let _ = root.next.p1.p2.set_capacitance(2e-6); // root deliberately not marked
    root.cycle();
}
