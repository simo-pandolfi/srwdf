// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! N-port parallel adaptors against equivalent structures.
//!
//! The O(N) scattering rounds differently from an explicit `S·a`, so the
//! comparisons use a tolerance instead of bit equality (expected relative
//! error ~1e-15). Run with `--nocapture` to print the error metrics.

#![deny(unused_must_use)]

mod common;

use common::{ScatterFnPtr, check, parallel_scatter, test_signal};
use srwdf::adaptors::rtype::RootRTypeAdaptor;
use srwdf::adaptors::{ParallelAdaptor, ParallelNAdaptor, RootParallelNAdaptor, SeriesAdaptor};
use srwdf::elements::{Capacitor, IdealVoltageSource, Inductor, ResistiveVoltageSource, Resistor};
use srwdf::node::{WdfNode, WdfRoot};

const FS: f64 = 48_000.0;
const N_SAMPLES: usize = 4_000;
const TOL: f64 = 1e-12;

/// Two children: `ParallelNAdaptor<_, 2>` against the binary `ParallelAdaptor`,
/// both loading a series resistor driven by an ideal source.
#[test]
fn parallel_n2_matches_binary_parallel() {
    let x = test_signal(N_SAMPLES);
    let mut a = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelNAdaptor::<_, 2>::new((Resistor::new(1_000.0), Capacitor::new(1e-6, FS))),
    ));
    let mut b = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(470.0),
        ParallelAdaptor::new(Resistor::new(1_000.0), Capacitor::new(1e-6, FS)),
    ));
    assert!((a.next.p2.port_resistance() - b.next.p2.port_resistance()).abs() < 1e-12);
    let (mut ya, mut yb) = (Vec::new(), Vec::new());
    for &v in &x {
        a.set_voltage(v);
        b.set_voltage(v);
        a.cycle();
        b.cycle();
        ya.push(a.next.p2.ports.1.wave_to_voltage());
        yb.push(b.next.p2.p2.wave_to_voltage());
    }
    check("ParallelNAdaptor<2> vs ParallelAdaptor", &ya, &yb, TOL);
}

/// Four children against two nested binary parallel adaptors, with an
/// impedance change applied through the root mid-run.
#[test]
fn parallel_n4_matches_nested_binary_with_refresh() {
    let x = test_signal(N_SAMPLES);
    let mut a = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(220.0),
        ParallelNAdaptor::<_, 4>::new((
            Resistor::new(1_000.0),
            Capacitor::new(1e-7, FS),
            Inductor::new(10e-3, FS),
            Resistor::new(3_300.0),
        )),
    ));
    let mut b = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(220.0),
        ParallelAdaptor::new(
            ParallelAdaptor::new(Resistor::new(1_000.0), Capacitor::new(1e-7, FS)),
            ParallelAdaptor::new(Inductor::new(10e-3, FS), Resistor::new(3_300.0)),
        ),
    ));
    let (mut ya, mut yb) = (Vec::new(), Vec::new());
    for (k, &v) in x.iter().enumerate() {
        if k == N_SAMPLES / 3 {
            if a.next.p2.ports.0.set_resistance(2_200.0) {
                a.request_refresh();
            }
            if b.next.p2.p1.p1.set_resistance(2_200.0) {
                b.request_refresh();
            }
        }
        a.set_voltage(v);
        b.set_voltage(v);
        a.cycle();
        b.cycle();
        ya.push(a.next.p2.ports.1.wave_to_voltage());
        yb.push(b.next.p2.p1.p2.wave_to_voltage());
    }
    check(
        "ParallelNAdaptor<4> vs nested ParallelAdaptor",
        &ya,
        &yb,
        TOL,
    );
}

/// Root variant against a `RootRTypeAdaptor` with the parallel scattering
/// matrix, with two impedance changes mid-run.
#[test]
fn root_parallel_n_matches_root_rtype() {
    let x = test_signal(N_SAMPLES);
    let ports = || {
        (
            ResistiveVoltageSource::new(1_000.0),
            Resistor::new(10_000.0),
            Capacitor::new(1e-6, FS),
            Inductor::new(0.1, FS),
        )
    };
    let mut a: RootParallelNAdaptor<_, 4> = RootParallelNAdaptor::new(ports());
    let mut b: RootRTypeAdaptor<_, ScatterFnPtr<4>, 4> =
        RootRTypeAdaptor::new(ports(), parallel_scatter::<4>);
    let (mut ya, mut yb) = (Vec::new(), Vec::new());
    for (k, &v) in x.iter().enumerate() {
        if k == N_SAMPLES / 4 {
            if a.ports.1.set_resistance(2_200.0) {
                a.request_refresh();
            }
            if b.ports.1.set_resistance(2_200.0) {
                b.request_refresh();
            }
        }
        if k == N_SAMPLES / 2 {
            if a.ports.2.set_capacitance(4.7e-7) {
                a.request_refresh();
            }
            if b.ports.2.set_capacitance(4.7e-7) {
                b.request_refresh();
            }
        }
        a.ports.0.set_voltage(v);
        b.ports.0.set_voltage(v);
        a.cycle();
        b.cycle();
        ya.push(a.ports.2.wave_to_voltage());
        yb.push(b.ports.2.wave_to_voltage());
    }
    check("RootParallelNAdaptor<4> vs RootRTypeAdaptor", &ya, &yb, TOL);
    assert_eq!(a.port_resistances(), b.port_resistances());
    let max_a = a
        .a_vals()
        .iter()
        .zip(b.a_vals())
        .map(|(p, q)| (p - q).abs())
        .fold(0.0, f64::max);
    assert!(max_a < TOL, "a_vals differ by {max_a:e}");
}
