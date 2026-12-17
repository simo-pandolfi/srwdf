// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Regression tests for the R-type evaluation-order corrections E1 and E2.
//!
//! The same RC low-pass is built three ways and compared with the analytic
//! bilinear response:
//!
//! * binary `SeriesAdaptor` (reference structure, unaffected by E1/E2);
//! * `RTypeAdaptor` as a three-port series junction (E2: pywdf 3a1dac9 gives
//!   a max abs error of ~2.1e-4 on the impulse response);
//! * `RootRTypeAdaptor` as a two-port parallel junction, resistive source ∥ C
//!   (E1: pywdf 3a1dac9 gives ~1.0e-2, with a one-sample delay).
//!
//! R = 1 kΩ, C = 1 µF, fs = 48 kHz. Run with `--nocapture` to print the
//! error metrics.

#![deny(unused_must_use)]

mod common;

use common::{
    ScatterFnPtr, SeriesJunction, check, impulse, parallel_scatter, rc_lowpass_bilinear,
    test_signal,
};
use srwdf::adaptors::rtype::{RTypeAdaptor, RootRTypeAdaptor};
use srwdf::adaptors::{PolarityInverter, SeriesAdaptor};
use srwdf::elements::{Capacitor, IdealVoltageSource, ResistiveVoltageSource, Resistor};
use srwdf::node::{WdfNode, WdfRoot};

const R: f64 = 1_000.0;
const C: f64 = 1e-6;
const FS: f64 = 48_000.0;
const N_SAMPLES: usize = 2_000;
/// Linear circuit, same arithmetic as the reference up to rounding.
const TOL: f64 = 1e-12;

fn binary_series(x: &[f64]) -> Vec<f64> {
    let mut root = IdealVoltageSource::new(PolarityInverter::new(SeriesAdaptor::new(
        Resistor::new(R),
        Capacitor::new(C, FS),
    )));
    x.iter()
        .map(|&v| {
            root.set_voltage(v);
            root.cycle();
            root.next.inner.p2.wave_to_voltage()
        })
        .collect()
}

fn rtype_series<const UP: usize>(x: &[f64]) -> Vec<f64> {
    let rtype: RTypeAdaptor<_, _, 3, UP> = RTypeAdaptor::new(
        (Resistor::new(R), Capacitor::new(C, FS)),
        SeriesJunction::<UP>,
    );
    let mut root = IdealVoltageSource::new(PolarityInverter::new(rtype));
    x.iter()
        .map(|&v| {
            root.set_voltage(v);
            root.cycle();
            root.next.inner.ports.1.wave_to_voltage()
        })
        .collect()
}

fn root_rtype_parallel(x: &[f64]) -> Vec<f64> {
    let mut root: RootRTypeAdaptor<_, ScatterFnPtr<2>, 2> = RootRTypeAdaptor::new(
        (ResistiveVoltageSource::new(R), Capacitor::new(C, FS)),
        parallel_scatter::<2>,
    );
    x.iter()
        .map(|&v| {
            root.ports.0.set_voltage(v);
            root.cycle();
            root.ports.1.wave_to_voltage()
        })
        .collect()
}

#[test]
fn binary_series_matches_bilinear() {
    for (name, x) in [
        ("impulse", impulse(N_SAMPLES)),
        ("test signal", test_signal(N_SAMPLES)),
    ] {
        let reference = rc_lowpass_bilinear(R, C, FS, &x);
        check(
            &format!("binary series, {name}"),
            &binary_series(&x),
            &reference,
            TOL,
        );
    }
}

/// E2: up-port row computed from the current waves.
#[test]
fn e2_rtype_series_matches_bilinear() {
    for (name, x) in [
        ("impulse", impulse(N_SAMPLES)),
        ("test signal", test_signal(N_SAMPLES)),
    ] {
        let reference = rc_lowpass_bilinear(R, C, FS, &x);
        check(
            &format!("RTypeAdaptor UP=0, {name}"),
            &rtype_series::<0>(&x),
            &reference,
            TOL,
        );
        check(
            &format!("RTypeAdaptor UP=2, {name}"),
            &rtype_series::<2>(&x),
            &reference,
            TOL,
        );
    }
}

/// E1: collect, scatter, distribute — no one-sample delay.
#[test]
fn e1_root_rtype_parallel_matches_bilinear() {
    for (name, x) in [
        ("impulse", impulse(N_SAMPLES)),
        ("test signal", test_signal(N_SAMPLES)),
    ] {
        let reference = rc_lowpass_bilinear(R, C, FS, &x);
        let y = root_rtype_parallel(&x);
        check(&format!("RootRTypeAdaptor, {name}"), &y, &reference, TOL);
    }
    // The impulse must appear in the first sample (pywdf: delayed by one).
    let y = root_rtype_parallel(&impulse(4));
    let reference = rc_lowpass_bilinear(R, C, FS, &impulse(4));
    assert!(y[0] > 0.0 && (y[0] - reference[0]).abs() < TOL);
}
