// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Leaf `Switch`: an adapted port (`b = 0`) whose resistance toggles between
//! `1e-15` Ω (closed) and `1e15` Ω (open), like a switched resistor.
//!
//! Regression test for a leaf reflecting `±a` of the previous sample, as the
//! pywdf terminations: open, with `Rp = 1e15`, a rounding-level current
//! becomes a wave of order 0.1 that is injected into the loop when the switch
//! closes again (error ~5e-3 in an R-C-L loop).

#![deny(unused_must_use)]

mod common;

use common::{check, test_signal};
use srwdf::adaptors::SeriesAdaptor;
use srwdf::elements::{
    Capacitor, IdealVoltageSource, Inductor, ResistiveVoltageSource, Resistor, Switch,
};
use srwdf::node::{WdfNode, WdfRoot};

const FS: f64 = 48_000.0;
const N_SAMPLES: usize = 4_000;
/// Resistances of the non-ideal reference switch (Ω).
const R_ON: f64 = 1e-12;
const R_OFF: f64 = 1e18;

/// Series loop: resistive source, capacitor, inductor.
type Loop = SeriesAdaptor<SeriesAdaptor<ResistiveVoltageSource, Capacitor>, Inductor>;

fn new_loop() -> Loop {
    SeriesAdaptor::new(
        SeriesAdaptor::new(
            ResistiveVoltageSource::new(1_000.0),
            Capacitor::new(1e-6, FS),
        ),
        Inductor::new(0.1, FS),
    )
}

/// Run the loop closed by `X` under a 0 V ideal source, toggling every 500
/// samples with `toggle(x, closed)`; return the capacitor voltage.
fn run<X: WdfNode>(x_node: X, toggle: impl Fn(&mut X, bool) -> bool) -> Vec<f64> {
    let x = test_signal(N_SAMPLES);
    let mut root = IdealVoltageSource::new(SeriesAdaptor::new(new_loop(), x_node));
    let mut closed = true;
    x.iter()
        .enumerate()
        .map(|(k, &xk)| {
            if k > 0 && k % 500 == 0 {
                closed = !closed;
                if toggle(&mut root.next.p2, closed) {
                    root.request_refresh();
                }
            }
            root.next.p1.p1.p1.set_voltage(xk);
            root.cycle();
            root.next.p1.p1.p2.wave_to_voltage()
        })
        .collect()
}

#[test]
fn reflects_zero_with_state_resistance() {
    let mut sw = Switch::new(true);
    sw.accept_incident(1.5);
    assert_eq!(sw.reflected_wave(), 0.0);
    assert_eq!(sw.port_resistance(), 1e-15);
    assert!(sw.set_closed(false));
    assert!(sw.refresh());
    sw.accept_incident(-2.0);
    assert_eq!(sw.reflected_wave(), 0.0);
    assert_eq!(sw.port_resistance(), 1e15);
}

#[test]
fn equals_resistor_switched_between_its_resistances() {
    let y_sw = run(Switch::new(true), |s, c| s.set_closed(c));
    let y_r = run(Resistor::new(1e-15), |r, c| {
        r.set_resistance(if c { 1e-15 } else { 1e15 })
    });
    assert_eq!(y_sw, y_r);
}

/// Against a better switch (1e-12 Ω / 1e18 Ω): the error is set by the
/// leakage of the open `Switch` (1e15 Ω), 1.8e-10 with this loop; the same
/// test with `RootSwitch` (ideal open) gives 1.8e-13, consistent with an
/// error that scales as 1 / R_OFF. With a reflecting leaf the capacitor
/// voltage reaches ~18 V after the first reclosing.
#[test]
fn toggling_matches_switched_resistor_in_series() {
    let y_sw = run(Switch::new(true), |s, c| s.set_closed(c));
    let y_ref = run(Resistor::new(R_ON), |r, c| {
        r.set_resistance(if c { R_ON } else { R_OFF })
    });
    check(
        "leaf Switch vs switched resistor in series, 7 toggles",
        &y_sw,
        &y_ref,
        1e-9,
    );
}
