// srwdf - Simple Rusted WDF
// Copyright (c) 2026 Simone Pandolfi
// Rust port of pywdf by Gustav Anthon (MIT) - see ATTRIBUTION.md
//
// SPDX-License-Identifier: MIT OR Apache-2.0

//! Impedance-update protocol: leaf flags, `refresh`, root marking,
//! `reset` with a pending refresh, sample-rate changes.
//!
//! "Matches a fresh tree" means: after the change and the refresh, the
//! circuit produces bit-identical output to a circuit built from scratch
//! with the new value.

#![deny(unused_must_use)]

mod common;

use common::{ScatterFnPtr, SeriesJunction, parallel_scatter, test_signal};
use srwdf::adaptors::rtype::{RTypeAdaptor, RootRTypeAdaptor};
use srwdf::adaptors::{ParallelAdaptor, PolarityInverter, RootParallelNAdaptor, SeriesAdaptor};
use srwdf::circuit::Circuit;
use srwdf::elements::nonlinear::{Diode, DiodePair};
use srwdf::elements::{
    Capacitor, IdealVoltageSource, Inductor, OpenCircuit, ResistiveVoltageSource, Resistor,
    ShortCircuit, Switch,
};
use srwdf::node::{WdfNode, WdfRoot};

const FS: f64 = 48_000.0;
const N_SAMPLES: usize = 1_000;

/// Assert two output sequences are bit-identical.
fn assert_bits_eq(label: &str, a: &[f64], b: &[f64]) {
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(
            x.to_bits(),
            y.to_bits(),
            "{label}: sample {k}: {x:e} != {y:e}"
        );
    }
}

// ── Leaf setters ─────────────────────────────────────────────────────────────

#[test]
fn unchanged_value_does_not_flag() {
    let mut r = Resistor::new(1_000.0);
    let mut c = Capacitor::new(1e-6, FS);
    let mut l = Inductor::new(1e-3, FS);
    let mut v = ResistiveVoltageSource::new(1_000.0);
    let mut sw = Switch::new(true);
    assert!(!r.set_resistance(1_000.0));
    assert!(!c.set_capacitance(1e-6));
    assert!(!c.prepare(FS));
    assert!(!l.set_inductance(1e-3));
    assert!(!l.prepare(FS));
    assert!(!v.set_resistance(1_000.0));
    assert!(!sw.set_closed(true));
    v.set_voltage(3.0); // input setter: never flags
    assert!(
        !(r.has_pending()
            || c.has_pending()
            || l.has_pending()
            || v.has_pending()
            || sw.has_pending())
    );

    // An unmarked root with no pending change runs without complaint.
    let mut root = IdealVoltageSource::new(SeriesAdaptor::new(r, c));
    assert!(!root.next.p1.set_resistance(1_000.0));
    root.cycle();
}

#[test]
fn changed_value_flags_until_refresh() {
    let mut c = Capacitor::new(1e-6, FS);
    assert!(c.set_capacitance(2.2e-6));
    assert!(c.has_pending());
    assert!(c.refresh());
    assert!(!c.has_pending());
    assert!(!c.refresh());
    assert_eq!(c.port_resistance(), 1.0 / (2.0 * 2.2e-6 * FS));

    let mut sw = Switch::new(true);
    assert!(sw.set_closed(false));
    assert!(sw.refresh());
    assert_eq!(sw.port_resistance(), 1e15);

    // Fixed terminations never change.
    assert!(!ShortCircuit::new().refresh());
    assert!(!OpenCircuit::new().refresh());
}

#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "invalid resistance")]
fn invalid_value_panics_in_debug() {
    let mut r = Resistor::new(1_000.0);
    let _ = r.set_resistance(f64::NAN);
}

// ── Adaptor refresh ──────────────────────────────────────────────────────────

/// Both children of a binary adaptor are visited (no short-circuit), so
/// both flags are cleared.
#[test]
fn refresh_visits_all_children() {
    let mut s = SeriesAdaptor::new(Resistor::new(1.0), Resistor::new(2.0));
    assert!(s.p1.set_resistance(5.0));
    assert!(s.p2.set_resistance(6.0));
    assert!(s.refresh());
    assert!(!s.p1.has_pending() && !s.p2.has_pending());
    assert_eq!(s.port_resistance(), 11.0);
}

/// Children changed but the adaptor's `Rp` is the same: `refresh` reports no
/// change to the parent, yet the adaptor's own coefficients are updated.
#[test]
fn unchanged_rp_is_not_propagated_but_coefficients_update() {
    let mut s = SeriesAdaptor::new(Resistor::new(1.0), Resistor::new(3.0));
    assert!(s.p1.set_resistance(2.0));
    assert!(s.p2.set_resistance(2.0));
    assert!(!s.refresh());
    assert_eq!(s.port_resistance(), 4.0);

    let mut a = IdealVoltageSource::new(s);
    let mut f = IdealVoltageSource::new(SeriesAdaptor::new(Resistor::new(2.0), Resistor::new(2.0)));
    a.set_voltage(1.0);
    f.set_voltage(1.0);
    a.cycle();
    f.cycle();
    assert_eq!(
        a.next.p1.wave_to_voltage().to_bits(),
        f.next.p1.wave_to_voltage().to_bits()
    );
}

/// Problem 1 of the review: a Series adaptor nested in an R-type. The
/// child change must reach the R-type's scattering matrix.
#[test]
fn series_nested_in_rtype_matches_fresh() {
    let make = |r1: f64| {
        let rtype: RTypeAdaptor<_, _, 3, 0> = RTypeAdaptor::new(
            (
                SeriesAdaptor::new(Resistor::new(r1), Resistor::new(500.0)),
                Capacitor::new(1e-6, FS),
            ),
            SeriesJunction::<0>,
        );
        IdealVoltageSource::new(PolarityInverter::new(rtype))
    };
    let mut a = make(500.0);
    let mut f = make(1_500.0);
    if a.next.inner.ports.0.p1.set_resistance(1_500.0) {
        a.request_refresh();
    }
    let x = test_signal(N_SAMPLES);
    let (mut ya, mut yf) = (Vec::new(), Vec::new());
    for &v in &x {
        a.set_voltage(v);
        f.set_voltage(v);
        a.cycle();
        f.cycle();
        ya.push(a.next.inner.ports.1.wave_to_voltage());
        yf.push(f.next.inner.ports.1.wave_to_voltage());
    }
    assert_eq!(a.next.inner.s_matrix(), f.next.inner.s_matrix());
    assert_bits_eq("Series nested in RTypeAdaptor", &ya, &yf);
}

// ── Roots: refresh matches a fresh tree ──────────────────────────────────────

#[test]
fn ideal_voltage_source_refresh_matches_fresh() {
    let make = |r: f64| {
        IdealVoltageSource::new(SeriesAdaptor::new(
            Resistor::new(r),
            ParallelAdaptor::new(Capacitor::new(1e-6, FS), Resistor::new(10_000.0)),
        ))
    };
    let mut a = make(1_000.0);
    let mut f = make(2_200.0);
    if a.next.p1.set_resistance(2_200.0) {
        a.request_refresh();
    }
    let (mut ya, mut yf) = (Vec::new(), Vec::new());
    for &v in &test_signal(N_SAMPLES) {
        a.set_voltage(v);
        f.set_voltage(v);
        a.cycle();
        f.cycle();
        ya.push(a.next.p2.p1.wave_to_voltage());
        yf.push(f.next.p2.p1.wave_to_voltage());
    }
    assert_bits_eq("IdealVoltageSource", &ya, &yf);
}

#[test]
fn diode_roots_refresh_matches_fresh() {
    let make = |r: f64| {
        Diode::new(
            SeriesAdaptor::new(ResistiveVoltageSource::new(r), Capacitor::new(1e-7, FS)),
            2.52e-9,
            25.85e-3,
            1.0,
        )
    };
    let mut a = make(1_000.0);
    let mut f = make(4_700.0);
    if a.next.p1.set_resistance(4_700.0) {
        a.request_refresh();
    }
    let (mut ya, mut yf) = (Vec::new(), Vec::new());
    for &v in &test_signal(N_SAMPLES) {
        a.next.p1.set_voltage(2.0 * v);
        f.next.p1.set_voltage(2.0 * v);
        a.cycle();
        f.cycle();
        ya.push(a.voltage());
        yf.push(f.voltage());
    }
    assert_bits_eq("Diode", &ya, &yf);

    let make = |r: f64| DiodePair::new(ResistiveVoltageSource::new(r), 2.52e-9, 25.85e-3, 1.0);
    let mut a = make(1_000.0);
    let mut f = make(4_700.0);
    if a.next.set_resistance(4_700.0) {
        a.request_refresh();
    }
    let (mut ya, mut yf) = (Vec::new(), Vec::new());
    for &v in &test_signal(N_SAMPLES) {
        a.next.set_voltage(2.0 * v);
        f.next.set_voltage(2.0 * v);
        a.cycle();
        f.cycle();
        ya.push(a.voltage());
        yf.push(f.voltage());
    }
    assert_bits_eq("DiodePair", &ya, &yf);

    // Root parameters: applied immediately, no marking.
    a.set_diode_params(1e-8, 25e-3, 2.0);
    f.set_diode_params(1e-8, 25e-3, 2.0);
    a.next.set_voltage(1.0);
    f.next.set_voltage(1.0);
    a.cycle();
    f.cycle();
    assert_eq!(a.voltage().to_bits(), f.voltage().to_bits());
}

#[test]
fn root_adaptors_refresh_matches_fresh() {
    let ports = |r: f64| {
        (
            ResistiveVoltageSource::new(1_000.0),
            Resistor::new(r),
            Capacitor::new(1e-6, FS),
        )
    };
    let mut a: RootRTypeAdaptor<_, ScatterFnPtr<3>, 3> =
        RootRTypeAdaptor::new(ports(10_000.0), parallel_scatter::<3>);
    let mut f: RootRTypeAdaptor<_, ScatterFnPtr<3>, 3> =
        RootRTypeAdaptor::new(ports(4_700.0), parallel_scatter::<3>);
    let mut p: RootParallelNAdaptor<_, 3> = RootParallelNAdaptor::new(ports(10_000.0));
    let mut pf: RootParallelNAdaptor<_, 3> = RootParallelNAdaptor::new(ports(4_700.0));
    if a.ports.1.set_resistance(4_700.0) {
        a.request_refresh();
    }
    if p.ports.1.set_resistance(4_700.0) {
        p.request_refresh();
    }
    let (mut ya, mut yf, mut yp, mut ypf) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for &v in &test_signal(N_SAMPLES) {
        a.ports.0.set_voltage(v);
        f.ports.0.set_voltage(v);
        p.ports.0.set_voltage(v);
        pf.ports.0.set_voltage(v);
        a.cycle();
        f.cycle();
        p.cycle();
        pf.cycle();
        ya.push(a.ports.2.wave_to_voltage());
        yf.push(f.ports.2.wave_to_voltage());
        yp.push(p.ports.2.wave_to_voltage());
        ypf.push(pf.ports.2.wave_to_voltage());
    }
    assert_eq!(a.s_matrix(), f.s_matrix());
    assert_bits_eq("RootRTypeAdaptor", &ya, &yf);
    assert_bits_eq("RootParallelNAdaptor", &yp, &ypf);
}

// ── Reset and marking ────────────────────────────────────────────────────────

#[test]
fn reset_keeps_pending_refresh() {
    let mut root = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(1_000.0),
        Resistor::new(1_000.0),
    ));
    if root.next.p1.set_resistance(3_000.0) {
        root.request_refresh();
    }
    root.reset();
    assert!(root.next.has_pending());
    root.cycle();
    assert!(!root.next.has_pending());
    assert_eq!(root.next.port_resistance(), 4_000.0);
}

#[test]
fn marking_without_change_is_harmless() {
    let mut root = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(1_000.0),
        Capacitor::new(1e-6, FS),
    ));
    root.request_refresh();
    root.set_voltage(1.0);
    root.cycle();
    assert_eq!(
        root.next.port_resistance(),
        1_000.0 + 1.0 / (2.0 * 1e-6 * FS)
    );
}

#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "not marked")]
fn unmarked_root_with_pending_change_panics_in_debug() {
    let mut root = IdealVoltageSource::new(SeriesAdaptor::new(
        Resistor::new(1_000.0),
        Resistor::new(1_000.0),
    ));
    let _ = root.next.p1.set_resistance(3_000.0); // root deliberately not marked
    root.cycle();
}

// ── Sample-rate change through the Circuit trait ─────────────────────────────

struct RcLowpass {
    root: IdealVoltageSource<PolarityInverter<SeriesAdaptor<Resistor, Capacitor>>>,
}

impl RcLowpass {
    fn new(fs: f64) -> Self {
        Self {
            root: IdealVoltageSource::new(PolarityInverter::new(SeriesAdaptor::new(
                Resistor::new(1_000.0),
                Capacitor::new(1e-6, fs),
            ))),
        }
    }
}

impl Circuit for RcLowpass {
    fn process_sample(&mut self, x: f64) -> f64 {
        self.root.set_voltage(x);
        self.root.cycle();
        self.root.next.inner.p2.wave_to_voltage()
    }

    fn update_sample_rate(&mut self, fs: f64) -> bool {
        let changed = self.root.next.inner.p2.prepare(fs);
        if changed {
            self.root.request_refresh();
        }
        changed
    }

    fn reset(&mut self) {
        self.root.reset();
    }
}

#[test]
fn set_sample_rate_matches_fresh_circuit() {
    let mut a = RcLowpass::new(48_000.0);
    for _ in 0..100 {
        a.process_sample(1.0); // charge the capacitor
    }
    a.set_sample_rate(96_000.0); // prepare, mark, reset
    let mut f = RcLowpass::new(96_000.0);
    let x = test_signal(N_SAMPLES);
    let ya: Vec<f64> = x.iter().map(|&v| a.process_sample(v)).collect();
    let yf: Vec<f64> = x.iter().map(|&v| f.process_sample(v)).collect();
    assert_bits_eq("set_sample_rate", &ya, &yf);
}

#[test]
fn unchanged_sample_rate_keeps_state() {
    let mut a = RcLowpass::new(48_000.0);
    let mut b = RcLowpass::new(48_000.0);
    for _ in 0..100 {
        a.process_sample(1.0);
        b.process_sample(1.0);
    }
    a.set_sample_rate(48_000.0); // no change: no reset
    assert_eq!(
        a.process_sample(0.0).to_bits(),
        b.process_sample(0.0).to_bits()
    );
}
